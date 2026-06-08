function f = reg_penalize(cp0, alpha0, Smesh, Tmesh, Km, sig, gammav, Nt)
%REG_PENALIZE Objective function for pairwise LDDMM registration.
%
% Combines:
%   - varifold attachment between the deformed source mesh and target mesh;
%   - LDDMM regularization on the momenta.
%
% Inputs:
%   cp0     : control points
%   alpha0  : momenta
%   Smesh   : source mesh with fields Points and ConnectivityList
%   Tmesh   : target mesh with fields Points and ConnectivityList
%   Km      : LDDMM kernel matrix
%   sig     : LDDMM and varifold kernel width
%   gammav  : varifold attachment weight
%   Nt      : number of LDDMM time steps
%
% Output:
%   f       : objective function value

    % Deform source vertices.
    Ti_points = lddmm_evolve(Smesh.Points, cp0, alpha0, sig, Nt);

    % Build deformed source mesh.
    Ti_mesh.Points = Ti_points;
    Ti_mesh.ConnectivityList = Smesh.ConnectivityList;

    % Varifold attachment.
    sigmaW = sig;
    blockSize = 500;
    data_term = varifold_distance_squared(Ti_mesh, Tmesh, sigmaW, blockSize);

    % LDDMM regularization.
    alpha0v = alpha0';
    reg_term = alpha0v(:)' * Km * alpha0v(:);

    f = data_term / gammav^2 + reg_term;

    if ~isfinite(f)
        f = 1e20;
    end
end