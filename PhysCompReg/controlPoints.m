function q = controlPoints(S, sig)
%CONTROLPOINTS Generate a regular grid of LDDMM control points.
%
% Inputs:
%   S   : point cloud, size N x 3
%   sig : grid spacing / kernel width
%
% Output:
%   q   : control points, size Ncp x 3

    xmin = min(S(:,1));
    xmax = max(S(:,1));
    np = floor((xmax - xmin) / sig);
    xc = xmin + (xmax - xmin - sig*np) / 2 + sig * (0:np);

    ymin = min(S(:,2));
    ymax = max(S(:,2));
    np = floor((ymax - ymin) / sig);
    yc = ymin + (ymax - ymin - sig*np) / 2 + sig * (0:np);

    zmin = min(S(:,3));
    zmax = max(S(:,3));
    np = floor((zmax - zmin) / sig);
    zc = zmin + (zmax - zmin - sig*np) / 2 + sig * (0:np);

    [xx, yy, zz] = meshgrid(xc, yc, zc);

    q = [xx(:), yy(:), zz(:)];
end