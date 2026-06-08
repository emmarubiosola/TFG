function temporal_smooth_stl_sequence(inputFolder, lambda, nPasses, outName)
%TEMPORAL_SMOOTH_STL_SEQUENCE Apply circular temporal smoothing to STL sequence.
%
% The input folder must contain:
%
%   t_1.stl, t_2.stl, ..., t_N.stl
%
% The smoothing is circular, so phase 1 is adjacent to phase N.
%
% Formula:
%
%   X_smooth(t) = (1 - lambda) X(t)
%               + lambda/2 * [X(t-1) + X(t+1)]
%
% Inputs:
%   inputFolder : folder containing t_*.stl files
%   lambda      : temporal smoothing weight in [0, 1]
%   nPasses     : number of smoothing passes
%   outName     : output folder name
%
% Output:
%   A folder containing the smoothed STL sequence and
%   temporal_smoothing_info.mat.

    if nargin < 2 || isempty(lambda)
        lambda = 0.15;
    end

    if nargin < 3 || isempty(nPasses)
        nPasses = 2;
    end

    if nargin < 4 || isempty(outName)
        outName = sprintf('smoothed_lambda_%0.2f_passes_%d', lambda, nPasses);
        outName = strrep(outName, '.', 'p');
    end

    if ~isfolder(inputFolder)
        error('Input folder does not exist: %s', inputFolder);
    end

    if ~(lambda >= 0 && lambda <= 1)
        error('lambda must be between 0 and 1.');
    end

    if nPasses < 1 || round(nPasses) ~= nPasses
        error('nPasses must be a positive integer.');
    end

    stlFiles = dir(fullfile(inputFolder, 't_*.stl'));

    if isempty(stlFiles)
        error('No t_*.stl files found in: %s', inputFolder);
    end

    %% Sort files by phase number

    phaseNums = nan(numel(stlFiles), 1);

    for i = 1:numel(stlFiles)
        tok = regexp(stlFiles(i).name, '^t_(\d+)\.stl$', 'tokens', 'once');

        if isempty(tok)
            error('Invalid file name: %s. Expected t_<phase>.stl.', stlFiles(i).name);
        end

        phaseNums(i) = str2double(tok{1});
    end

    [phaseNums, ord] = sort(phaseNums);
    stlFiles = stlFiles(ord);

    nPhases = numel(stlFiles);

    fprintf('Temporal smoothing: %d phases, lambda = %.3f, nPasses = %d\n', ...
        nPhases, lambda, nPasses);

    %% Read STL sequence

    firstPath = fullfile(stlFiles(1).folder, stlFiles(1).name);
    [header0, N0, normals0, V10, V20, V30, attr0] = readBinarySTL(firstPath);

    V1 = zeros(N0, 3, nPhases, 'single');
    V2 = zeros(N0, 3, nPhases, 'single');
    V3 = zeros(N0, 3, nPhases, 'single');
    normals = zeros(N0, 3, nPhases, 'single');

    V1(:,:,1) = V10;
    V2(:,:,1) = V20;
    V3(:,:,1) = V30;
    normals(:,:,1) = normals0;

    for t = 2:nPhases
        filePath = fullfile(stlFiles(t).folder, stlFiles(t).name);
        [~, Nt, nt, v1t, v2t, v3t, ~] = readBinarySTL(filePath);

        if Nt ~= N0
            error('Phase %d (%s) has %d triangles; expected %d.', ...
                phaseNums(t), stlFiles(t).name, Nt, N0);
        end

        V1(:,:,t) = v1t;
        V2(:,:,t) = v2t;
        V3(:,:,t) = v3t;
        normals(:,:,t) = nt;
    end

    %% Smooth vertices

    V1s = smoothCircular(V1, lambda, nPasses);
    V2s = smoothCircular(V2, lambda, nPasses);
    V3s = smoothCircular(V3, lambda, nPasses);

    %% Write output sequence

    parentOut = fileparts(inputFolder);

    if isempty(parentOut)
        parentOut = pwd;
    end

    outFolder = fullfile(parentOut, outName);

    if ~exist(outFolder, 'dir')
        mkdir(outFolder);
    end

    for t = 1:nPhases
        v1 = V1s(:,:,t);
        v2 = V2s(:,:,t);
        v3 = V3s(:,:,t);

        nrm = computeFacetNormals(v1, v2, v3);

        outFile = fullfile(outFolder, sprintf('t_%d.stl', phaseNums(t)));
        writeBinarySTL(outFile, header0, nrm, v1, v2, v3, attr0);
    end

    params.inputFolder = inputFolder;
    params.outFolder = outFolder;
    params.lambda = lambda;
    params.nPasses = nPasses;
    params.nPhases = nPhases;
    params.nTriangles = N0;
    params.phaseNums = phaseNums;

    save(fullfile(outFolder, 'temporal_smoothing_info.mat'), 'params');

    fprintf('Temporal smoothing completed. Output folder:\n%s\n', outFolder);
end

%% ========================================================================
%  Local helper functions
% ========================================================================

function Xs = smoothCircular(X, lambda, nPasses)

    Xs = X;
    nPhases = size(X, 3);

    for k = 1:nPasses
        Xnew = Xs;

        for t = 1:nPhases
            tm1 = mod(t - 2, nPhases) + 1;
            tp1 = mod(t, nPhases) + 1;

            Xnew(:,:,t) = ...
                (1 - lambda) * Xs(:,:,t) + ...
                (lambda / 2) * (Xs(:,:,tm1) + Xs(:,:,tp1));
        end

        Xs = Xnew;
    end
end

function [header, nTri, normals, v1, v2, v3, attr] = readBinarySTL(filePath)

    fid = fopen(filePath, 'rb');

    if fid == -1
        error('Could not open file: %s', filePath);
    end

    c = onCleanup(@() fclose(fid)); %#ok<NASGU>

    header = fread(fid, 80, '*uint8');
    nTri = fread(fid, 1, 'uint32');

    raw = fread(fid, [50, double(nTri)], '*uint8');

    if numel(raw) ~= 50 * double(nTri)
        error('Incomplete or corrupt STL file: %s', filePath);
    end

    raw = raw';

    vals = typecast(reshape(raw(:,1:48)', 1, []), 'single');
    vals = reshape(vals, 12, [])';

    normals = vals(:,1:3);
    v1 = vals(:,4:6);
    v2 = vals(:,7:9);
    v3 = vals(:,10:12);
    attr = typecast(reshape(raw(:,49:50)', 1, []), 'uint16')';
end

function writeBinarySTL(filePath, header, normals, v1, v2, v3, attr)

    nTri = size(v1, 1);

    fid = fopen(filePath, 'wb');

    if fid == -1
        error('Could not write file: %s', filePath);
    end

    c = onCleanup(@() fclose(fid)); %#ok<NASGU>

    header = uint8(header(:));

    if numel(header) < 80
        header(end+1:80) = 0;
    elseif numel(header) > 80
        header = header(1:80);
    end

    fwrite(fid, header, 'uint8');
    fwrite(fid, uint32(nTri), 'uint32');

    vals = [normals, v1, v2, v3]';

    bytes48 = typecast(single(vals(:)), 'uint8');
    bytes48 = reshape(bytes48, 48, nTri)';

    bytes2 = reshape(typecast(uint16(attr(:)), 'uint8'), 2, nTri)';

    out = [bytes48, bytes2]';

    fwrite(fid, out(:), 'uint8');
end

function nrm = computeFacetNormals(v1, v2, v3)

    a = v2 - v1;
    b = v3 - v1;

    nrm = cross(a, b, 2);

    lens = sqrt(sum(nrm.^2, 2));
    valid = lens > 0;

    nrm(valid,:) = nrm(valid,:) ./ lens(valid);
    nrm(~valid,:) = 0;

    nrm = single(nrm);
end