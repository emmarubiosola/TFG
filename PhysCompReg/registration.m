function [cp, alphaOpt] = registration(Smesh, Tmesh, sig, gammav, Nt)
%REGISTRATION Register two meshes without point correspondence.
%
% Uses LDDMM deformation with varifold surface attachment.
%
% Inputs:
%   Smesh  : source mesh with fields Points and ConnectivityList
%   Tmesh  : target mesh with fields Points and ConnectivityList
%   sig    : LDDMM kernel width
%   gammav : varifold attachment weight
%   Nt     : number of LDDMM time steps
%
% Outputs:
%   cp       : control points
%   alphaOpt : optimized momenta, size Ncp x 3

    cp = controlPoints(Smesh.Points, sig);
    alpha0 = zeros(size(cp));

    Km = kernelMatrix(cp, sig);

    options = optimoptions(@fminunc, ...
        'Display', 'iter', ...
        'MaxFunEvals', 10000, ...
        'MaxIter', 100, ...
        'TolFun', 1e-3, ...
        'TolX', 1e-3);

    alphaOpt = fminunc(@(alpha) reg_penalize(cp, alpha, Smesh, Tmesh, Km, sig, gammav, Nt), ...
                       alpha0, options);
end