function Qterms = relativeVelocity(meshFolder, boundaryFiles, Np, T)
%RELATIVEVELOCITY Compute boundary-motion flux terms from moving STL meshes.
%
% For each boundary:
%
%   Q_boundary = integral_boundary(u_b · n) dA
%
% implemented using face-center velocities, face normals and triangle areas.
%
% Inputs:
%   meshFolder    : folder containing t_1.stl ... t_Np.stl
%   boundaryFiles : struct with boundary triangle indices, e.g. boundaryFiles.MV
%   Np            : number of cardiac phases
%   T             : cardiac period [s]
%
% Output:
%   Qterms        : struct containing Qterms.MV, etc. Units are mL/s.
%
% Assumption:
%   mesh coordinates are in mm and all phases share the same triangulation.

    if nargin < 4
        error('relativeVelocity requires meshFolder, boundaryFiles, Np and T.');
    end

    if isempty(Np) || ~isscalar(Np) || Np <= 0
        error('Np must be a positive scalar.');
    end

    if isempty(T) || ~isscalar(T) || T <= 0
        error('T must be a positive scalar in seconds.');
    end

    if ~isfolder(meshFolder)
        error('meshFolder does not exist: %s', meshFolder);
    end

    if ~isstruct(boundaryFiles) || isempty(fieldnames(boundaryFiles))
        error('boundaryFiles must be a non-empty struct.');
    end

    %% Read first mesh

    firstFile = fullfile(meshFolder, 't_1.stl');

    if ~isfile(firstFile)
        error('Missing STL file: %s', firstFile);
    end

    F0 = stlread(firstFile);
    M0 = normalizeMesh(F0);

    Nv  = size(M0.Points, 1);
    Nel = size(M0.ConnectivityList, 1);

    Xv = zeros(Nv, 3, Np);
    normals = zeros(Nel, 3, Np);
    area = zeros(Nel, Np);
    volume = zeros(Np, 1);

    Itr = M0.ConnectivityList;

    %% Read geometry

    for i = 1:Np
        fileName = fullfile(meshFolder, sprintf('t_%d.stl', i));

        if ~isfile(fileName)
            error('Missing STL file: %s', fileName);
        end

        Ti = stlread(fileName);
        Mi = normalizeMesh(Ti);

        if size(Mi.Points, 1) ~= Nv
            error('Phase %d has %d vertices; expected %d.', ...
                i, size(Mi.Points,1), Nv);
        end

        if size(Mi.ConnectivityList, 1) ~= Nel
            error('Phase %d has %d triangles; expected %d.', ...
                i, size(Mi.ConnectivityList,1), Nel);
        end

        Xv(:,:,i) = Mi.Points;

        normals(:,:,i) = computeFaceNormals(Mi.Points, Mi.ConnectivityList);
        area(:,i) = getArea(Mi.Points, Mi.ConnectivityList);

        volume(i) = stlVolume(Mi.Points', Mi.ConnectivityList');
    end

    %% Face-center positions

    xf = zeros(Nel, 3, Np);

    for i = 1:Np
        P = Xv(:,:,i);

        xf(:,:,i) = ...
            (P(Itr(:,1),:) + P(Itr(:,2),:) + P(Itr(:,3),:)) / 3;
    end

    %% Face-center velocities

    dt = T / Np;
    vf = deriveV(xf, dt);

    %% Boundary-motion fluxes

    Qterms = struct();

    names = fieldnames(boundaryFiles);

    for k = 1:numel(names)
        name = names{k};

        idx = readBoundaryIndices(boundaryFiles.(name));

        if any(idx < 1) || any(idx > Nel)
            error('%s contains triangle indices outside [1, %d].', name, Nel);
        end

        Q = zeros(Np, 1);

        for i = 1:Np
            Q_mm3_s = sum(dot(vf(idx,:,i), normals(idx,:,i), 2) .* area(idx,i));
            Q(i) = Q_mm3_s * 1e-3; % mm^3/s -> mL/s
        end

        Qterms.(name) = Q;

        fprintf('%s computed. Range = [%.6e, %.6e] mL/s\n', ...
            name, min(Q), max(Q));
    end

    %% Metadata

    Qterms.volume_mL = volume * 1e-3;
    Qterms.meshFolder = meshFolder;
    Qterms.Np = Np;
    Qterms.T = T;
    Qterms.units = 'mL/s';
    Qterms.description = 'Boundary-motion terms computed from moving STL sequence.';

end

%% ========================================================================
%  Local helper functions
% ========================================================================

function M = normalizeMesh(F)

    if isa(F, 'triangulation')
        M.Points = F.Points;
        M.ConnectivityList = F.ConnectivityList;
        return;
    end

    if isstruct(F)
        if isfield(F, 'Points')
            M.Points = F.Points;
        elseif isfield(F, 'vertices')
            M.Points = F.vertices;
        else
            error('Mesh struct does not contain Points or vertices.');
        end

        if isfield(F, 'ConnectivityList')
            M.ConnectivityList = F.ConnectivityList;
        elseif isfield(F, 'faces')
            M.ConnectivityList = F.faces;
        else
            error('Mesh struct does not contain ConnectivityList or faces.');
        end

        return;
    end

    error('Unsupported stlread output.');
end

function normals = computeFaceNormals(P, F)

    P1 = P(F(:,1), :);
    P2 = P(F(:,2), :);
    P3 = P(F(:,3), :);

    n = cross(P2 - P1, P3 - P1, 2);

    lens = vecnorm(n, 2, 2);

    normals = zeros(size(n));
    valid = lens > eps;

    normals(valid,:) = n(valid,:) ./ lens(valid);
end

function idx = readBoundaryIndices(inputData)

    if isnumeric(inputData)
        idx = inputData(:);

    elseif ischar(inputData) || isstring(inputData)
        fileName = char(inputData);

        if ~isfile(fileName)
            error('Boundary index file does not exist: %s', fileName);
        end

        raw = readmatrix(fileName);
        raw = raw(:);
        raw = raw(isfinite(raw));

        idx = raw;

    else
        error('Boundary input must be numeric vector or filename.');
    end

    idx = round(idx(:));
    idx = unique(idx);

    if isempty(idx)
        error('Boundary index list is empty.');
    end
end