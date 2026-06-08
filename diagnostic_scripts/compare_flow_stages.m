%% compare_flow_stages.m
% Optional diagnostic script.
%
% Compares flow compatibility before and after optimization.
%
% Final LA formulation:
%
%   fluxTarget = PV1 + PV2 + PV3 + PV4 - MV_clipped
%   fluxClosed = dVdt + Q_MV
%
% This script assumes that main_LA_physcomp_pipeline.m has already generated
% the corrected STL sequence in ./phases_corr_smoothed_sig30/.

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
corrFolder   = fullfile(projectFolder, 'phases_corr_smoothed_sig30');
vrelFile     = fullfile(diagFolder, 'vrel.mat');

%% ------------------------------------------------------------------------
%  Load Q_MV
% -------------------------------------------------------------------------

if ~isfile(vrelFile)
    error('Missing vrel.mat: %s', vrelFile);
end

tmpVrel = load(vrelFile);

if ~isfield(tmpVrel, 'Qterms')
    error('vrel.mat exists but does not contain Qterms.');
end

Qterms = tmpVrel.Qterms;

if isfield(tmpVrel, 'T') && abs(tmpVrel.T - T) > 1e-12
    warning('vrel.mat was computed with T = %.6f s, but this script uses T = %.6f s.', ...
        tmpVrel.T, T);
end

Q_MV = get_Qterm_local(Qterms, 'MV', Np);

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

%% ------------------------------------------------------------------------
%  Compute dV/dt before and after optimization
% -------------------------------------------------------------------------

meshSeqBefore = load_stl_sequence_local(smoothFolder, Np);
topBefore = meshSeqBefore{iref};

pointsBefore = zeros(size(topBefore.Points,1), 3, Np);
for i = 1:Np
    pointsBefore(:,:,i) = meshSeqBefore{i}.Points;
end

[V_before, dVdt_before] = compute_volume_curve_local(pointsBefore, topBefore, T);

meshSeqAfter = load_stl_sequence_local(corrFolder, Np);
topAfter = meshSeqAfter{iref};

pointsAfter = zeros(size(topAfter.Points,1), 3, Np);
for i = 1:Np
    pointsAfter(:,:,i) = meshSeqAfter{i}.Points;
end

[V_after, dVdt_after] = compute_volume_curve_local(pointsAfter, topAfter, T);

%% ------------------------------------------------------------------------
%  Residuals
% -------------------------------------------------------------------------

fluxClosed_initial_noValve = dVdt_before;
fluxClosed_initial_withValve = dVdt_before + Q_MV;
fluxClosed_optimized_withValve = dVdt_after + Q_MV;

res_initial_noValve = fluxClosed_initial_noValve - fluxTarget;
res_initial_withValve = fluxClosed_initial_withValve - fluxTarget;
res_optimized_withValve = fluxClosed_optimized_withValve - fluxTarget;

fprintf('\nRMS residuals [mL/s]\n');
fprintf('--------------------\n');
fprintf('Initial, no valve velocity:      %.6e\n', sqrt(mean(res_initial_noValve.^2)));
fprintf('Initial, with valve velocity:    %.6e\n', sqrt(mean(res_initial_withValve.^2)));
fprintf('Optimized, with valve velocity:  %.6e\n', sqrt(mean(res_optimized_withValve.^2)));

fprintf('\nVolume ranges [mL]\n');
fprintf('------------------\n');
fprintf('Before optimization: %.6f\n', max(V_before) - min(V_before));
fprintf('After optimization:  %.6f\n', max(V_after) - min(V_after));

%% ------------------------------------------------------------------------
%  Derived curves
% -------------------------------------------------------------------------

fluxTarget_with_MVmotion = fluxTarget - Q_MV;

PVsum_unshifted = PV1f(:) + PV2f(:) + PV3f(:) + PV4f(:);
target_unshifted = PVsum_unshifted - MVf(:);

%% ------------------------------------------------------------------------
%  Figures
% -------------------------------------------------------------------------

figure;
plot(1:Np, fluxTarget, 'k', 'LineWidth', 2.5);
hold on;
plot(1:Np, fluxClosed_initial_noValve, '--', 'LineWidth', 1.5);
plot(1:Np, fluxClosed_initial_withValve, '-.', 'LineWidth', 1.8);
plot(1:Np, fluxClosed_optimized_withValve, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title(sprintf('Flow compatibility comparison, target shifted by %d phases', flowShift));
legend(sprintf('Measured target shifted %d: PVsum - MV clipped', flowShift), ...
       'Initial: dV/dt', ...
       'Initial: dV/dt + Q_{MV}', ...
       'Optimized: dV/dt + Q_{MV}', ...
       'Location', 'best');
saveas(gcf, fullfile(diagFolder, 'flow_comparison_PVin_MVout_shifted.png'));

figure;
plot(1:Np, res_initial_noValve, '--', 'LineWidth', 1.5);
hold on;
plot(1:Np, res_initial_withValve, '-.', 'LineWidth', 1.8);
plot(1:Np, res_optimized_withValve, 'LineWidth', 2);
yline(0, 'k-');
grid on;
xlabel('Phase');
ylabel('Residual [mL/s]');
title(sprintf('Flow residual comparison, target shifted by %d phases', flowShift));
legend('Initial: dV/dt - target', ...
       'Initial: dV/dt + Q_{MV} - target', ...
       'Optimized: dV/dt + Q_{MV} - target', ...
       'zero', ...
       'Location', 'best');
saveas(gcf, fullfile(diagFolder, 'flow_residual_comparison_PVin_MVout_shifted.png'));

figure;
plot(1:Np, V_before, '--', 'LineWidth', 1.5);
hold on;
plot(1:Np, V_after, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Volume [mL]');
title('Volume before and after flow optimization');
legend('Before optimization', 'After optimization', 'Location', 'best');
saveas(gcf, fullfile(diagFolder, 'volume_comparison_before_after_shifted.png'));

figure;
plot(1:Np, Q_MV, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Q_{MV} [mL/s]');
title('Mitral boundary-motion term');
saveas(gcf, fullfile(diagFolder, 'QMV_used_in_comparison.png'));

figure;
plot(1:Np, fluxTarget, 'k', 'LineWidth', 2.5);
hold on;
plot(1:Np, fluxTarget_with_MVmotion, 'LineWidth', 2.2);
plot(1:Np, dVdt_before, '--', 'LineWidth', 1.5);
plot(1:Np, dVdt_after, 'LineWidth', 2);
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title(sprintf('Equivalent dV/dt target, target shifted by %d phases', flowShift));
legend('Measured target: PVsum - MV clipped', ...
       'Equivalent target: measured target - Q_{MV}', ...
       'Initial: dV/dt', ...
       'Optimized: dV/dt', ...
       'Location', 'best');
saveas(gcf, fullfile(diagFolder, 'measured_target_with_QMV_correction.png'));

figure;
plot(1:Np, PVsum_unshifted, 'LineWidth', 2);
hold on;
plot(1:Np, MVf, 'LineWidth', 2);
plot(1:Np, target_unshifted, 'k', 'LineWidth', 2.5);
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
saveas(gcf, fullfile(diagFolder, 'measured_flow_balance_MVclipped_unshifted.png'));

figure;
plot(1:Np, MVf_raw, '--', 'LineWidth', 1.8);
hold on;
plot(1:Np, MVf, 'LineWidth', 2.2);
yline(0, 'k--');
grid on;
xlabel('Phase');
ylabel('Flow [mL/s]');
title('Mitral flow raw vs clipped');
legend('MV raw', 'MV clipped', 'zero', 'Location', 'best');
saveas(gcf, fullfile(diagFolder, 'MV_raw_vs_clipped.png'));

%% ------------------------------------------------------------------------
%  Save numerical comparison
% -------------------------------------------------------------------------

comparison.T = T;
comparison.flowScaleToMLs = flowScaleToMLs;
comparison.flowShift = flowShift;
comparison.flowConvention = 'PVsum - MV_clipped';

comparison.PV1f = PV1f;
comparison.PV2f = PV2f;
comparison.PV3f = PV3f;
comparison.PV4f = PV4f;
comparison.MVf_raw = MVf_raw;
comparison.MVf = MVf;
comparison.qt_raw = qt_raw;
comparison.qt = qt;

comparison.PVsum_unshifted = PVsum_unshifted;
comparison.target_unshifted = target_unshifted;

comparison.fluxTarget = fluxTarget;
comparison.fluxTarget_with_MVmotion = fluxTarget_with_MVmotion;
comparison.Q_MV = Q_MV;

comparison.V_before = V_before;
comparison.V_after = V_after;
comparison.dVdt_before = dVdt_before;
comparison.dVdt_after = dVdt_after;

comparison.fluxClosed_initial_noValve = fluxClosed_initial_noValve;
comparison.fluxClosed_initial_withValve = fluxClosed_initial_withValve;
comparison.fluxClosed_optimized_withValve = fluxClosed_optimized_withValve;

comparison.res_initial_noValve = res_initial_noValve;
comparison.res_initial_withValve = res_initial_withValve;
comparison.res_optimized_withValve = res_optimized_withValve;

comparison.rms_initial_noValve = sqrt(mean(res_initial_noValve.^2));
comparison.rms_initial_withValve = sqrt(mean(res_initial_withValve.^2));
comparison.rms_optimized_withValve = sqrt(mean(res_optimized_withValve.^2));

comparison.volumeRange_before = max(V_before) - min(V_before);
comparison.volumeRange_after = max(V_after) - min(V_after);

save(fullfile(diagFolder, 'flow_stage_comparison_PVin_MVout_shifted.mat'), 'comparison');

fprintf('\nSaved corrected comparison figures and data in %s\n', diagFolder);

%% ========================================================================
%  Local helper functions
% ========================================================================

function meshSeq = load_stl_sequence_local(folderName, Np)

    if ~isfolder(folderName)
        error('Folder does not exist: %s', folderName);
    end

    meshSeq = cell(Np,1);

    for i = 1:Np
        fileName = fullfile(folderName, sprintf('t_%d.stl', i));

        if ~isfile(fileName)
            error('Missing STL file: %s', fileName);
        end

        Ft = stlread(fileName);
        meshSeq{i} = normalize_stlread_output_local(Ft);
    end
end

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

function Q = get_Qterm_local(Qterms, fieldName, Np)

    if isfield(Qterms, fieldName)
        Q = Qterms.(fieldName);

        if numel(Q) ~= Np
            error('Qterms.%s has %d entries; expected %d.', ...
                fieldName, numel(Q), Np);
        end

        Q = Q(:);
    else
        Q = zeros(Np,1);
    end
end