%% main_LA_physcomp_pipeline.m
% Unified LA physics-compatible registration pipeline.
%
% Final LA formulation:
%
%   fluxTarget = PV1 + PV2 + PV3 + PV4 - MV_clipped
%   fluxClosed = dVdt + Q_MV
%
% The full pipeline can run:
%   1) Initial anatomical registration
%   2) Temporal smoothing
%   3) Mitral boundary-motion computation
%   4) Flow-compatible optimization
%   5) Similarity check

clear;
close all;
clc;

addpath('PhysCompReg');

%% ------------------------------------------------------------------------
%  Global parameters
% -------------------------------------------------------------------------

Np = 30;
iref = 8;
sig = 30;
T = 0.6;                        % Cardiac period [s], 100 bpm

% Objective parameters
params.sigma_x = 3.5;
params.sigma_phi = 0.075;
params.xi1 = 1;
params.xi2 = 1;

% Flow preprocessing
params.flowShift = 7;
params.flowNormalization = 'global_rms';

flowScaleToMLs = 1e6;           % m^3/s -> mL/s

targetNumPointsGlobal = 2500;

% Folders
flowFolder   = './data_flow';
uncorrFolder = './phases_uncorr';
initFolder   = './phases_init_varifold';
smoothFolder = './smoothed_lambda_0p15_passes_2';
corrFolder   = './phases_corr_smoothed_sig30';
diagFolder   = './diagnostics';

% Temporal smoothing
smoothLambda = 0.15;
smoothPasses = 2;

% Pipeline switches
runInitialRegistration = true;
runTemporalSmoothing   = true;
runValveVelocity       = true;
runFlowOptimization    = true;
runSimilarityCheck     = true;

% Boundary-motion terms
useBoundaryMotionTerms = true;
vrelFile = fullfile(diagFolder, 'vrel.mat');
valveVelocityScript = fullfile('valve_velocity', 'compute_relative_velocity_main.m');

if ~exist(diagFolder, 'dir')
    mkdir(diagFolder);
end

fprintf('\n============================================================\n');
fprintf('LA physics-compatible registration pipeline\n');
fprintf('============================================================\n');

%% ------------------------------------------------------------------------
%  STEP 1. Read anatomical data for initial registration
% -------------------------------------------------------------------------

meshSeq = [];

if runInitialRegistration
    fprintf('\nSTEP 1: Reading uncorrected anatomical sequence...\n');

    meshSeq = cell(Np,1);

    for i = 1:Np
        fileName = fullfile(uncorrFolder, sprintf('t_%d.stl', i));

        if ~isfile(fileName)
            error('Missing STL file: %s', fileName);
        end

        Ft = stlread(fileName);
        M = normalize_stlread_output(Ft);
        M = reduceMeshToTargetPoints(M, targetNumPointsGlobal);

        meshSeq{i} = M;
    end

    fprintf('Loaded %d uncorrected phases from %s\n', Np, uncorrFolder);
else
    fprintf('\nSTEP 1: Initial anatomical data loading skipped.\n');
end

%% ------------------------------------------------------------------------
%  STEP 2. Read and preprocess measured flow data
% -------------------------------------------------------------------------

fprintf('\nSTEP 2: Reading and preprocessing measured flow data...\n');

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
if params.flowShift ~= 0
    qt = circshift(qt, params.flowShift, 1);
end

% Final target convention:
% pulmonary veins are inflow and mitral valve is outflow.
fluxTarget = qt(:,1) + qt(:,2) + qt(:,3) + qt(:,4) - qt(:,5);

fprintf('Flow preprocessing completed.\n');
fprintf('  T = %.3f s\n', T);
fprintf('  Flow shift = %d phases\n', params.flowShift);
fprintf('  MV negative samples clipped = %d/%d\n', ...
    sum(MVf_raw < 0), numel(MVf_raw));
fprintf('  Target RMS = %.6e mL/s\n', sqrt(mean(fluxTarget.^2)));

save(fullfile(diagFolder, 'flow_data_newformulation.mat'), ...
    'PV1', 'PV2', 'PV3', 'PV4', 'MV', ...
    'PV1f', 'PV2f', 'PV3f', 'PV4f', ...
    'MVf_raw', 'MVf', ...
    'qt_raw', 'qt', 'T', 'params', 'flowScaleToMLs', ...
    'fluxTarget', 'flowFolder');

%% ------------------------------------------------------------------------
%  STEP 3. Initial anatomical registration
% -------------------------------------------------------------------------

if runInitialRegistration
    fprintf('\nSTEP 3: Running initial anatomical registration...\n');

    stopAfterInit = true;
    F = meshSeq{iref};

    xInit = physcompreg(meshSeq, F, qt, T, sig, params, stopAfterInit);

    save(fullfile(diagFolder, 'initial_registration_workspace.mat'), ...
        'xInit', 'meshSeq', 'F', 'qt', 'qt_raw', 'T', 'sig', 'params', ...
        'targetNumPointsGlobal', '-v7.3');

    fprintf('Initial anatomical registration completed.\n');
else
    fprintf('\nSTEP 3: Initial anatomical registration skipped.\n');

    if ~isfolder(initFolder)
        warning('Initial folder does not exist: %s', initFolder);
    end
end

%% ------------------------------------------------------------------------
%  STEP 4. Temporal smoothing
% -------------------------------------------------------------------------

if runTemporalSmoothing
    fprintf('\nSTEP 4: Running temporal smoothing...\n');

    if ~isfolder(initFolder)
        error('Initial registration folder does not exist: %s', initFolder);
    end

    temporal_smooth_stl_sequence(initFolder, smoothLambda, smoothPasses);

    if ~isfolder(smoothFolder)
        error('Expected smoothed folder does not exist: %s', smoothFolder);
    end

    fprintf('Temporal smoothing completed.\n');
else
    fprintf('\nSTEP 4: Temporal smoothing skipped.\n');

    if ~isfolder(smoothFolder)
        error(['Smoothed folder does not exist: %s\n', ...
               'Either run smoothing or provide the folder from a previous run.'], ...
               smoothFolder);
    end
end

%% ------------------------------------------------------------------------
%  STEP 5. Load smoothed sequence
% -------------------------------------------------------------------------

fprintf('\nSTEP 5: Loading smoothed sequence...\n');

meshSeqInit = cell(Np,1);

for i = 1:Np
    fileName = fullfile(smoothFolder, sprintf('t_%d.stl', i));

    if ~isfile(fileName)
        error('Missing smoothed STL file: %s', fileName);
    end

    Ft = stlread(fileName);
    meshSeqInit{i} = normalize_stlread_output(Ft);
end

top = meshSeqInit{iref};

Nv = size(top.Points,1);
xbt_points = zeros(Nv, 3, Np);

for i = 1:Np
    if size(meshSeqInit{i}.Points,1) ~= Nv
        error('Phase %d has %d points; expected %d.', ...
            i, size(meshSeqInit{i}.Points,1), Nv);
    end

    xbt_points(:,:,i) = meshSeqInit{i}.Points;
end

fprintf('Loaded %d smoothed phases.\n', Np);

%% ------------------------------------------------------------------------
%  STEP 6. Compute or load boundary-motion terms
% -------------------------------------------------------------------------

fprintf('\nSTEP 6: Boundary-motion terms...\n');

if useBoundaryMotionTerms && runValveVelocity
    if ~isfile(valveVelocityScript)
        error('Valve velocity script not found: %s', valveVelocityScript);
    end

    run(valveVelocityScript);

    if ~isfile(vrelFile)
        error('Expected vrel.mat was not created: %s', vrelFile);
    end
elseif useBoundaryMotionTerms
    if ~isfile(vrelFile)
        error(['vrel.mat not found at %s.\n', ...
               'Either set runValveVelocity = true or provide diagnostics/vrel.mat.'], ...
               vrelFile);
    end
end

if useBoundaryMotionTerms
    tmpVrel = load(vrelFile);

    if ~isfield(tmpVrel, 'Qterms')
        error('vrel.mat exists but does not contain Qterms.');
    end

    Qterms = tmpVrel.Qterms;

    if isfield(tmpVrel, 'T')
        if abs(tmpVrel.T - T) > 1e-12
            error(['vrel.mat was computed with T = %.6f s, ', ...
                   'but main uses T = %.6f s.'], tmpVrel.T, T);
        end
    else
        warning('vrel.mat does not contain T.');
    end

    Q_MV = get_Qterm_main_local(Qterms, 'MV', Np);

    fprintf('Boundary-motion terms loaded.\n');
    fprintf('  Q_MV RMS = %.6e mL/s\n', sqrt(mean(Q_MV.^2)));
else
    Qterms = struct();
    Q_MV = zeros(Np,1);
    fprintf('Boundary-motion terms disabled.\n');
end

%% ------------------------------------------------------------------------
%  STEP 7. Diagnostics before optimization
% -------------------------------------------------------------------------

fprintf('\nSTEP 7: Computing pre-optimization flow residual...\n');

[V_before, dVdt_before] = compute_volume_curve_local(xbt_points, top, T);

fluxClosedBefore = dVdt_before + Q_MV;
flowErrorBefore = fluxClosedBefore - fluxTarget;

fprintf('Before optimization:\n');
fprintf('  Volume range = %.6f mL\n', max(V_before) - min(V_before));
fprintf('  RMS flow error = %.6e mL/s\n', sqrt(mean(flowErrorBefore.^2)));

save(fullfile(diagFolder, 'before_flow_optimization_newformulation.mat'), ...
    'V_before', 'dVdt_before', 'fluxClosedBefore', ...
    'flowErrorBefore', 'fluxTarget', 'qt', 'qt_raw', 'T', 'Qterms', 'params');

%% ------------------------------------------------------------------------
%  STEP 8. Flow-compatible optimization
% -------------------------------------------------------------------------

fprintf('\nSTEP 8: Flow-compatible optimization...\n');

cp = controlPoints(top.Points, sig);
Ncp = size(cp,1);
alpha0 = zeros(Ncp, 3, Np);

tic;
f0 = pcr_penalize(alpha0, cp, xbt_points, top, qt, T, sig, params, Qterms);
t_f0 = toc;

fprintf('Initial objective f0 = %.6e\n', f0);
fprintf('Single objective evaluation time = %.3f s\n', t_f0);

options = optimoptions(@fminunc, ...
    'Display','iter', ...
    'MaxFunEvals',10e6, ...
    'MaxIter',100, ...
    'TolFun',1e-3, ...
    'TolX',1e-3);

if runFlowOptimization
    alphaOpt = fminunc(@(alpha) pcr_penalize(alpha, cp, xbt_points, top, qt, T, sig, params, Qterms), ...
        alpha0, options);
else
    alphaOpt = alpha0;
end

fprintf('Optimization completed.\n');

save(fullfile(diagFolder, 'flow_optimization_newformulation.mat'), ...
    'alphaOpt', 'alpha0', 'cp', 'qt', 'qt_raw', 'T', 'sig', 'params', ...
    'Qterms', 'useBoundaryMotionTerms', 'iref', 'f0', 't_f0', '-v7.3');

%% ------------------------------------------------------------------------
%  STEP 9. Write corrected STL sequence
% -------------------------------------------------------------------------

fprintf('\nSTEP 9: Writing corrected STL sequence...\n');

if ~exist(corrFolder, 'dir')
    mkdir(corrFolder);
end

x = cell(Np,1);
xCorr_points = zeros(size(xbt_points));

for i = 1:Np
    x{i}.Points = lddmm_evolve(top.Points, cp, alphaOpt(:,:,i), sig, 2);
    x{i}.ConnectivityList = top.ConnectivityList;

    xCorr_points(:,:,i) = x{i}.Points;

    G = triangulation(top.ConnectivityList, x{i}.Points);
    stlwrite(G, fullfile(corrFolder, sprintf('t_%d.stl', i)));
end

fprintf('Corrected STL sequence written to: %s\n', corrFolder);

save('workspace_flow_smoothed_LA_sig30.mat', ...
    'x', 'alphaOpt', 'alpha0', 'cp', 'qt', 'qt_raw', 'T', ...
    'sig', 'params', 'Qterms', 'iref', '-v7.3');

save(fullfile(diagFolder, 'corrected_sequence_newformulation.mat'), ...
    'x', 'xCorr_points', 'alphaOpt', 'alpha0', 'cp', ...
    'qt', 'qt_raw', 'T', 'sig', 'params', 'Qterms', ...
    'useBoundaryMotionTerms', 'iref', 'top', '-v7.3');

%% ------------------------------------------------------------------------
%  STEP 10. Diagnostics after optimization
% -------------------------------------------------------------------------

fprintf('\nSTEP 10: Computing post-optimization flow residual...\n');

[V_after, dVdt_after] = compute_volume_curve_local(xCorr_points, top, T);

fluxClosedAfter = dVdt_after + Q_MV;
flowErrorAfter = fluxClosedAfter - fluxTarget;

fprintf('After optimization:\n');
fprintf('  Volume range = %.6f mL\n', max(V_after) - min(V_after));
fprintf('  RMS flow error before = %.6e mL/s\n', sqrt(mean(flowErrorBefore.^2)));
fprintf('  RMS flow error after  = %.6e mL/s\n', sqrt(mean(flowErrorAfter.^2)));

save(fullfile(diagFolder, 'after_flow_optimization_newformulation.mat'), ...
    'V_after', 'dVdt_after', 'fluxClosedAfter', 'flowErrorAfter', ...
    'V_before', 'dVdt_before', 'fluxClosedBefore', 'flowErrorBefore', ...
    'fluxTarget', 'qt', 'qt_raw', 'T', 'Qterms', 'params');

%% ------------------------------------------------------------------------
%  STEP 11. Optional similarity check
% -------------------------------------------------------------------------

if runSimilarityCheck
    fprintf('\nSTEP 11: Running similarity check...\n');

    try
        results = mesh_similarity_vs_uncorr(corrFolder, uncorrFolder, ...
            fullfile(diagFolder, 'similarity_corrected_vs_uncorr.csv'));

        save(fullfile(diagFolder, 'similarity_corrected_vs_uncorr.mat'), ...
            'results');

    catch ME
        warning('Similarity check failed: %s', ME.message);
    end
else
    fprintf('\nSTEP 11: Similarity check skipped.\n');
end

%% ------------------------------------------------------------------------
%  STEP 12. Save final workspace
% -------------------------------------------------------------------------

fprintf('\nSTEP 12: Saving final workspace...\n');

save('workspace_LA_physcomp_pipeline_newformulation.mat', '-v7.3');

fprintf('\nPipeline completed successfully.\n');
fprintf('Corrected STL folder: %s\n', corrFolder);
fprintf('Diagnostics folder: %s\n', diagFolder);

%% ========================================================================
%  Local helper functions
% ========================================================================

function M = normalize_stlread_output(Ft)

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
            error('stlread struct does not contain Points or vertices.');
        end

        if isfield(Ft, 'ConnectivityList')
            M.ConnectivityList = Ft.ConnectivityList;
        elseif isfield(Ft, 'faces')
            M.ConnectivityList = Ft.faces;
        else
            error('stlread struct does not contain ConnectivityList or faces.');
        end

        return;
    end

    error('Unsupported stlread output type.');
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

function Q = get_Qterm_main_local(Qterms, fieldName, Np)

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