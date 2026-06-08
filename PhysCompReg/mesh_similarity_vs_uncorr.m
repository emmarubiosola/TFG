function results = mesh_similarity_vs_uncorr(newFolder, uncorrFolder, outCsv)
%MESH_SIMILARITY_VS_UNCORR Compare two STL sequences phase by phase.
%
% Computes approximate symmetric nearest-neighbor distances between each
% corrected mesh and the corresponding uncorrected reference mesh.
%
% Inputs:
%   newFolder    : folder containing the new STL sequence
%   uncorrFolder : folder containing the reference STL sequence
%   outCsv       : output CSV file
%
% Output:
%   results      : table with one row per phase
%
% Metrics:
%   similarityPct      = 100 * max(0, 1 - meanSymDist / diagRef)
%   meanSymDist_mm     = mean symmetric nearest-neighbor distance
%   p95SymDist_mm      = 95th percentile of symmetric distance
%   hausdorffApprox_mm = approximate symmetric Hausdorff distance

    if nargin < 3 || isempty(outCsv)
        outCsv = 'mesh_similarity_results.csv';
    end

    if ~isfolder(newFolder)
        error('newFolder does not exist: %s', newFolder);
    end

    if ~isfolder(uncorrFolder)
        error('uncorrFolder does not exist: %s', uncorrFolder);
    end

    newFiles = sort_files_by_phase(dir(fullfile(newFolder, '*.stl')));
    refFiles = sort_files_by_phase(dir(fullfile(uncorrFolder, '*.stl')));

    if isempty(newFiles)
        error('No STL files found in newFolder: %s', newFolder);
    end

    if isempty(refFiles)
        error('No STL files found in uncorrFolder: %s', uncorrFolder);
    end

    n = min(numel(newFiles), numel(refFiles));

    if numel(newFiles) ~= numel(refFiles)
        warning('Different number of files: new=%d, reference=%d. Comparing %d phases.', ...
            numel(newFiles), numel(refFiles), n);
    end

    phase = zeros(n,1);
    fileNew = strings(n,1);
    fileRef = strings(n,1);

    similarityPct = zeros(n,1);
    meanSymDist_mm = zeros(n,1);
    p95SymDist_mm = zeros(n,1);
    hausdorffApprox_mm = zeros(n,1);

    for i = 1:n
        newPath = fullfile(newFiles(i).folder, newFiles(i).name);
        refPath = fullfile(refFiles(i).folder, refFiles(i).name);

        [Pnew, ~] = read_stl_points(newPath);
        [Pref, ~] = read_stl_points(refPath);

        if isempty(Pnew) || isempty(Pref)
            error('Could not read vertices from:\n%s\n%s', newPath, refPath);
        end

        [~, d_new_to_ref] = knnsearch(Pref, Pnew, 'K', 1);
        [~, d_ref_to_new] = knnsearch(Pnew, Pref, 'K', 1);

        allD = [d_new_to_ref; d_ref_to_new];

        meanSym = mean(allD);
        p95Sym = prctile(allD, 95);
        hausApprox = max(allD);

        bbMin = min(Pref, [], 1);
        bbMax = max(Pref, [], 1);
        diagRef = norm(bbMax - bbMin);

        if diagRef <= eps
            simPct = 0;
        else
            simPct = 100 * max(0, 1 - meanSym / diagRef);
        end

        phase(i) = extract_phase_number(newFiles(i).name, i);
        fileNew(i) = string(newFiles(i).name);
        fileRef(i) = string(refFiles(i).name);

        similarityPct(i) = simPct;
        meanSymDist_mm(i) = meanSym;
        p95SymDist_mm(i) = p95Sym;
        hausdorffApprox_mm(i) = hausApprox;

        fprintf('Phase %d | Similarity = %.2f %% | meanSymDist = %.4f mm\n', ...
            phase(i), simPct, meanSym);
    end

    results = table(phase, fileNew, fileRef, similarityPct, ...
        meanSymDist_mm, p95SymDist_mm, hausdorffApprox_mm);

    writetable(results, outCsv);

    fprintf('\nResults saved to: %s\n', outCsv);
    fprintf('\nGlobal summary:\n');
    fprintf('  Mean similarity: %.2f %%\n', mean(similarityPct));
    fprintf('  Mean symmetric distance: %.4f mm\n', mean(meanSymDist_mm));
    fprintf('  Mean P95 distance: %.4f mm\n', mean(p95SymDist_mm));
    fprintf('  Mean approximate Hausdorff distance: %.4f mm\n', mean(hausdorffApprox_mm));
end

%% ========================================================================
%  Local helper functions
% ========================================================================

function files = sort_files_by_phase(files)

    phaseNums = zeros(numel(files), 1);

    for k = 1:numel(files)
        phaseNums(k) = extract_phase_number(files(k).name, k);
    end

    [~, idx] = sort(phaseNums);
    files = files(idx);
end

function num = extract_phase_number(filename, defaultNum)

    tokens = regexp(filename, '\d+', 'match');

    if isempty(tokens)
        num = defaultNum;
    else
        num = str2double(tokens{end});

        if isnan(num)
            num = defaultNum;
        end
    end
end

function [P, T] = read_stl_points(filename)

    P = [];
    T = [];

    try
        s = stlread(filename);

        if isa(s, 'triangulation')
            P = s.Points;
            T = s.ConnectivityList;
            return;
        end

        if isstruct(s)
            if isfield(s, 'Points')
                P = s.Points;
            elseif isfield(s, 'vertices')
                P = s.vertices;
            end

            if isfield(s, 'ConnectivityList')
                T = s.ConnectivityList;
            elseif isfield(s, 'faces')
                T = s.faces;
            end

            if ~isempty(P)
                return;
            end
        end
    catch
    end

    try
        [T, P] = stlread(filename);

        if ~isempty(P)
            return;
        end
    catch
    end

    error('Could not read STL file: %s', filename);
end