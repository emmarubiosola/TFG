function [V, dVdt] = compute_volume_curve(pointsSeq, meshTemplate, T)
%COMPUTE_VOLUME_CURVE Compute volume and dV/dt from a mesh sequence.
%
% Inputs:
%   pointsSeq    : point sequence, size Nv x 3 x Np
%   meshTemplate : mesh with field ConnectivityList
%   T            : cardiac period [s]
%
% Outputs:
%   V            : volume curve [mL], size Np x 1
%   dVdt         : volume derivative [mL/s], size Np x 1
%
% Assumption:
%   mesh coordinates are in mm.

    Np = size(pointsSeq, 3);
    V = zeros(Np, 1);

    for i = 1:Np
        G = triangulation(meshTemplate.ConnectivityList, pointsSeq(:,:,i));
        V(i) = stlVolume(G.Points', G.ConnectivityList');
    end

    V = V * 1e-3; % mm^3 -> mL

    dt = T / Np;

    dVdt = zeros(Np, 1);
    dVdt(2:end-1) = (V(3:end) - V(1:end-2)) / (2*dt);
    dVdt(1)       = (V(2) - V(end))       / (2*dt);
    dVdt(end)     = (V(1) - V(end-1))     / (2*dt);
end