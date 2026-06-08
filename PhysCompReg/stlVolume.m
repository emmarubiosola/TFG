function [totalVolume, totalArea] = stlVolume(p, t)
%STLVOLUME Compute enclosed volume and surface area of a triangular mesh.
%
% Inputs:
%   p : vertex coordinates, size 3 x nPoints
%   t : triangle indices, size 3 x nTriangles
%
% Outputs:
%   totalVolume : enclosed volume
%   totalArea   : total surface area
%
% Assumption:
%   Triangle orientation is consistent and normals point outwards.

    d13 = [p(1,t(2,:)) - p(1,t(3,:)); ...
           p(2,t(2,:)) - p(2,t(3,:)); ...
           p(3,t(2,:)) - p(3,t(3,:))];

    d12 = [p(1,t(1,:)) - p(1,t(2,:)); ...
           p(2,t(1,:)) - p(2,t(2,:)); ...
           p(3,t(1,:)) - p(3,t(2,:))];

    cr = cross(d13, d12, 1);

    crNorm = sqrt(cr(1,:).^2 + cr(2,:).^2 + cr(3,:).^2);
    area = 0.5 * crNorm;

    totalArea = sum(area);

    zMean = (p(3,t(1,:)) + p(3,t(2,:)) + p(3,t(3,:))) / 3;
    nz = -cr(3,:) ./ crNorm;

    volume = area .* zMean .* nz;

    totalVolume = sum(volume);
end