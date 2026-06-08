function x = physcompreg(meshSeq, top, qt, T, sig, params, stopAfterInit) %#ok<INUSD>
%PHYSCOMPREG Initial anatomical registration of time-varying LA meshes.
%
% Registers all phases to a common reference phase using LDDMM deformation
% and varifold surface attachment. The initialized sequence is written to:
%
%   ./phases_init_varifold/
%
% In the final pipeline, this function is used only for initial anatomical
% registration. Flow-compatible optimization is performed later in
% main_LA_physcomp_pipeline.m after temporal smoothing.
%
% Inputs:
%   meshSeq : cell array of meshes with fields Points and ConnectivityList
%   sig     : LDDMM kernel width
%
% Output:
%   x       : cell array of initialized registered meshes

    if nargin < 7 || isempty(stopAfterInit)
        stopAfterInit = true;
    end

    Np = length(meshSeq);
    iref = 8;

    fprintf('Initial anatomical registration using phase t_%d as reference.\n', iref);

    %% Reference control points

    cp = controlPoints(meshSeq{iref}.Points, sig);
    lcp = size(cp, 1);

    alpha = zeros(lcp, 3, Np);

    %% Output folder

    outFolder = './phases_init_varifold';

    if ~exist(outFolder, 'dir')
        mkdir(outFolder);
    end

    %% Initial registration parameters

    reductionFactor = 0.2;
    Nt_init = 5;
    gammav_init = 0.05;

    Sred = reduceMeshForRegistration(meshSeq{iref}, reductionFactor);

    %% Register each phase to the reference

    for i = 1:Np
        fprintf('  Registering phase %2d/%2d\n', i, Np);

        if i == iref
            alpha(:,:,i) = zeros(lcp, 3);
            Ti_points = meshSeq{iref}.Points;

        else
            Tred = reduceMeshForRegistration(meshSeq{i}, reductionFactor);

            [~, alpha_i] = registration(Sred, Tred, sig, gammav_init, Nt_init);

            if size(alpha_i,1) ~= lcp
                error(['Control point mismatch in phase %d.\n', ...
                       'registration returned %d control points, but reference cp has %d.'], ...
                       i, size(alpha_i,1), lcp);
            end

            alpha(:,:,i) = alpha_i;

            Ti_points = lddmm_evolve(meshSeq{iref}.Points, cp, alpha(:,:,i), sig, Nt_init);
        end

        Gi = triangulation(meshSeq{iref}.ConnectivityList, Ti_points);
        stlwrite(Gi, fullfile(outFolder, sprintf('t_%d.stl', i)));
    end

    %% Return initialized sequence

    x = cell(Np, 1);

    for i = 1:Np
        x{i}.Points = lddmm_evolve(meshSeq{iref}.Points, cp, alpha(:,:,i), sig, Nt_init);
        x{i}.ConnectivityList = meshSeq{iref}.ConnectivityList;
    end

    fprintf('Initial anatomical registration completed. Output folder:\n%s\n', outFolder);

    if ~stopAfterInit
        warning(['physcompreg now performs only initial anatomical registration. ', ...
                 'Flow-compatible optimization is handled in main_LA_physcomp_pipeline.m.']);
    end
end