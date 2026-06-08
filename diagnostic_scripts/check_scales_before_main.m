%% check_scales_before_main.m
% Optional diagnostic script.
%
% Checks consistency of:
%   - dV/dt from the smoothed STL sequence
%   - Q_MV from diagnostics/vrel.mat
%   - measured target flow from CSV data
%
% Final LA formulation:
%   fluxTarget = PV1 + PV2 + PV3 + PV4 - MV_clipped
%   fluxClosed = dVdt + Q_MV

clear;
close all;
clc;

thisScript = mfilename('fullpath');
scriptFolder = fileparts(thisScript);
projectFolder = fileparts(scriptFolder);

addpath(fullfile(projectFolder, 'PhysCompReg'));

%% ------------------------------------------------------------------------
%  Configuration
% -------------------------------------------------------------------------

Np = 30;
T = 0.6;
iref = 8;

flowScaleToMLs = 1e6;
flowShift = 7;

flowFolder   = fullfile(projectFolder, 'data_flow');
diagFolder   = fullfile(projectFolder, 'diagnostics');
smoothFolder = fullfile(projectFolder, 'smoothed_lambda_0p15_passes_2');
vrelFile     = fullfile(diagFolder, 'vrel.mat');

%% ------------------------------------------------------------------------
%  Load Q_MV
% -------------------------------------------------------------------------

if ~isfile(vrelFile)
    error('Missing vrel.mat: %s', vrelFile);
end

tmp = load(vrelFile);

if ~isfield(tmp, 'Qterms') || ~isfield(tmp.Qterms, 'MV')
    error('vrel.mat does not contain Qterms.MV.');
end

Q_MV = tmp.Qterms.MV(:);

if numel(Q_MV) ~= Np
    error('Q_MV has %d entries; expected %d.', numel(Q_MV), Np);
end

if isfield(tmp, 'T') && abs(tmp.T - T) > 1e-12
    warning('vrel.mat was computed with T = %.6f s, but this script uses T = %.6f s.', ...
        tmp.T, T);
end

fprintf('\nQ_MV RMS = %.6e mL/s\n', sqrt(mean(Q_MV.^2)));

%% ------------------------------------------------------------------------
%  Read and preprocess measured flows
% -------------------------------------------------------------------------

PV1 = csvread(fullfile(flowFolder, 'paf_4443111_LI.csv'), 1, 0);
PV2 = csvread(fullfile(flowFolder, 'paf_4443111_LS.csv'), 1, 0);
PV3 = csvread(fullfile(flowFolder, 'paf_4443111_RS.csv'), 1, 0);
PV4 = csvread(fullfile(flowFolder, 'paf_4443111_RI.csv'), 1, 0);
MV  = csvread(fullfile(flowFolder, 'paf_4443111_MV.csv'), 1, 0);

if size(PV1,1) ~= Np || size(PV2,1) ~= Np || size(PV3,1) ~= Np || ...
   size(PV4,1) ~= Np || size(MV,1) ~= Np
    error('All flow files must contain exactly %d rows.', Np);
end

PV1f = PV1(:,1) * flowScaleToMLs;
PV2f = PV2(:,1) * flowScaleToMLs;
PV3f = PV3(:,1) * flowScaleToMLs;
PV4f = PV4(:,1) * flowScaleToMLs;

MVf_raw = MV(:,1) * flowScaleToMLs;
MVf = MVf_raw;
MVf(MVf < 0) = 0;

qt_raw = [PV1f(:), PV2f(:), PV3f(:), PV4f(:), MVf(:)];

qt = qt_raw;
if flowShift ~= 0
    qt = circshift(qt, flowShift, 1);
end

fluxTarget = qt(:,1) + qt(:,2) + qt(:,3) + qt(:,4) - qt(:,5);

fprintf('\nMeasured target summary:\n');
fprintf('  shift = %d phases\n', flowShift);
fprintf('  RMS   = %.6e mL/s\n', sqrt(mean(fluxTarget.^2)));
fprintf('  mean  = %.6e mL/s\n', mean(fluxTarget));
fprintf('  MV negative samples clipped = %d/%d\n', ...
    sum(MVf_raw < 0), numel(MVf_raw));

%% ------------------------------------------------------------------------
%  Load smoothed geometry and compute dV/dt
% -------------------------------------------------------------------------

meshSeq = cell(Np,1);

for i = 1:Np
    fileName = fullfile(smoothFolder, sprintf('t_%d.stl', i));

    if ~isfile(fileName)
        error('Missing STL file: %s', fileName);
    end

    Ft = stlread(fileName);
    meshSeq{i} = normalize_stlread_output_local(Ft);
end

top = meshSeq{iref};

pointsSeq = zeros(size(top.Points,1), 3, Np);

for i = 1:Np
    pointsSeq(:,:,i) = meshSeq{i}.Points;
end

[V, dVdt] = compute_volume_curve_local(pointsSeq, top, T);

fluxClosed_noQ = dVdt;
fluxClosed_withQ = dVdt + Q_MV;
fluxTarget_equiv_dVdt = fluxTarget - Q_MV;

%% ------------------------------------------------------------------------
%  Numerical diagnostics
% -------------------------------------------------------------------------

fprintf('\nScale diagnostics\n');
fprintf('=================\n');
fprintf('T                         = %.6f s\n', T);
fprintf('flowScaleToMLs            = %.6e\n', flowScaleToMLs);
fprintf('flowShift                 = %d phases\n', flowShift);
fprintf('target convention         = PV1 + PV2 + PV3 + PV4 - MV_clipped\n');

fprintf('\nVolume\n');
fprintf('------\n');
fprintf('V range                   = %.6f mL\n', max(V)-min(V));

fprintf('\nFlow magnitudes [mL/s]\n');
fprintf('----------------------\n');
fprintf('dVdt                      min %+10.3f | max %+10.3f | RMS %10.3f\n', ...
    min(dVdt), max(dVdt), sqrt(mean(dVdt.^2)));
fprintf('Q_MV                      min %+10.3f | max %+10.3f | RMS %10.3f\n', ...
    min(Q_MV), max(Q_MV), sqrt(mean(Q_MV.^2)));
fprintf('dVdt + Q_MV               min %+10.3f | max %+10.3f | RMS %10.3f\n', ...
    min(fluxClosed_withQ), max(fluxClosed_withQ), sqrt(mean(fluxClosed_withQ.^2)));
fprintf('fluxTarget                min %+10.3f | max %+10.3f | RMS %10.3f\n', ...
    min(fluxTarget), max(fluxTarget), sqrt(mean(fluxTarget.^2)));

fprintf('\nResiduals before optimization [mL/s]\n');
fprintf('------------------------------------\n');
fprintf('dVdt - fluxTarget                   RMS %.3f\n', ...
    sqrt(mean((fluxClosed_noQ - fluxTarget).^2)));
fprintf('(dVdt + Q_MV) - fluxTarget          RMS %.3f\n', ...
    sqrt(mean((fluxClosed_withQ - fluxTarget).^2)));
fprintf('dVdt - (fluxTarget - Q_MV)          RMS %.3f\n', ...
    sqrt(mean((dVdt - fluxTarget_equiv_dVdt).^2)));

%% ------------------------------------------------------------------------
%  Temporal shift diagnostic
% -------------------------------------------------------------------------

fprintf('\nShift test\n');
fprintf('==========\n');

bestRMS_noQ = inf;
bestShift_noQ = 0;

bestRMS_withQ = inf;
bestShift_withQ = 0;

rms_noQ_all = zeros(Np,1);
rms_withQ_all = zeros(Np,1);

fluxTarget_unshifted = ...
    qt_raw(:,1) + qt_raw(:,2) + qt_raw(:,3) + qt_raw(:,4) - qt_raw(:,5);

for sh = 0:Np-1
    fluxTarget_sh = circshift(fluxTarget_unshifted, sh);

    rms_noQ = sqrt(mean((dVdt - fluxTarget_sh).^2));
    rms_withQ = sqrt(mean((dVdt + Q_MV - fluxTarget_sh).^2));

    rms_noQ_all(sh+1) = rms_noQ;
    rms_withQ_all(sh+1) = rms_withQ;

    if rms_noQ < bestRMS_noQ
        bestRMS_noQ = rms_noQ;
        bestShift_noQ = sh;
    end

    if rms_withQ < bestRMS_withQ
        bestRMS_withQ = rms_withQ;
        bestShift_withQ = sh;
    end

    fprintf('shift = %2d | RMS dVdt-target = %8.3f | RMS dVdt+QMV-target = %8.3f\n', ...
        sh, rms_noQ, rms_withQ);
end

fprintf('\nBest shift without Q_MV: %d | RMS = %.3f mL/s\n', ...
    bestShift_noQ, bestRMS_noQ);
fprintf('Best shift with Q_MV:    %d | RMS = %.3f mL/s\n', ...
    bestShift_withQ, bestRMS_withQ);

%% ------------------------------------------------------------------------
%  Figures
% -------------------------------------------------------------------------

figure;
plot(1:Np, fluxTarget, 'k', 'LineWidth', 2.5);
hold on;
plot(1:Np, fluxClosed_noQ, '--', 'LineWidth', 1.5);
plot(1:Np, fluxClosed_withQ, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title(sprintf('Scale check: target shifted by %d phases', flowShift));
legend('Measured target: PVsum - MV clipped', ...
       'dV/dt', ...
       'dV/dt + Q_{MV}', ...
       'Location', 'best');

figure;
plot(1:Np, fluxTarget_equiv_dVdt, 'k', 'LineWidth', 2.5);
hold on;
plot(1:Np, dVdt, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title('Equivalent target for dV/dt');
legend('fluxTarget - Q_{MV}', ...
       'dV/dt', ...
       'Location', 'best');

figure;
plot(0:Np-1, rms_noQ_all, '--o', 'LineWidth', 1.5);
hold on;
plot(0:Np-1, rms_withQ_all, '-o', 'LineWidth', 2);
grid on;
xlabel('Applied shift to measured target [phases]');
ylabel('RMS residual [mL/s]');
title('Temporal shift test');
legend('dVdt - target', 'dVdt + Q_{MV} - target', 'Location', 'best');

figure;
fluxTarget_best = circshift(fluxTarget_unshifted, bestShift_withQ);
plot(1:Np, fluxTarget_best, 'k', 'LineWidth', 2.5);
hold on;
plot(1:Np, dVdt + Q_MV, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title(sprintf('Best temporal alignment, shift = %d', bestShift_withQ));
legend('Measured target shifted', 'dV/dt + Q_{MV}', 'Location', 'best');

PVsum = PV1f + PV2f + PV3f + PV4f;

figure;
plot(1:Np, PVsum, 'LineWidth', 2);
hold on;
plot(1:Np, MVf, 'LineWidth', 2);
plot(1:Np, PVsum - MVf, 'k', 'LineWidth', 2.5);
yline(0, 'k--');
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title('Measured flow balance before temporal shift');
legend('PVsum = PV1+PV2+PV3+PV4', ...
       'MV clipped', ...
       'Target = PVsum - MV clipped', ...
       'zero', ...
       'Location', 'best');

%% ========================================================================
%  Local helper functions
% ========================================================================

function M = normalize_stlread_output_local(Ft)

    if isa(Ft, 'triangulation')
        M.Points = Ft.Points;
        M.ConnectivityList = Ft.ConnectivityList;
        return;
    end

    if isstruct(Ft)
        if isfield(Ft, 'Points')
            M.Points = Ft.Points;
        elseif isfield(Ft, 'vertices')
            M.Points = Ft.vertices;
        else
            error('stlread output does not contain Points or vertices.');
        end

        if isfield(Ft, 'ConnectivityList')
            M.ConnectivityList = Ft.ConnectivityList;
        elseif isfield(Ft, 'faces')
            M.ConnectivityList = Ft.faces;
        else
            error('stlread output does not contain ConnectivityList or faces.');
        end

        return;
    end

    error('Unsupported stlread output.');
end

function [V, dVdt] = compute_volume_curve_local(pointsSeq, meshTemplate, T)

    Np = size(pointsSeq,3);
    V = zeros(Np,1);

    for i = 1:Np
        G = triangulation(meshTemplate.ConnectivityList, pointsSeq(:,:,i));
        V(i) = stlVolume(G.Points', G.ConnectivityList');
    end

    V = V * 1e-3; % mm^3 -> mL

    dt = T / Np;

    dVdt = zeros(Np,1);
    dVdt(2:end-1) = (V(3:end) - V(1:end-2)) / (2*dt);
    dVdt(1)       = (V(2) - V(end))       / (2*dt);
    dVdt(end)     = (V(1) - V(end-1))     / (2*dt);
end