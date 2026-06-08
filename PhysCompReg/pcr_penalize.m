function f = pcr_penalize(alpha, cp, xbt, top, qt, T, sig, params, Qterms)
%PCR_PENALIZE Objective function for LA flow-compatible registration.
%
% Final flow balance:
%   flux_closed = dVdt + Q_MV
%   flux_open   = PV1 + PV2 + PV3 + PV4 - MV_clipped
%
% qt must already be converted to mL/s, temporally aligned, and preprocessed.
% Q_MV is computed from the STL sequence and is not shifted.

    if nargin < 9 || isempty(Qterms)
        Qterms = struct();
    end

    %% Parameters

    iref = 8;
    Np = size(qt, 1);
    Nt = 2;

    sigma_x   = params.sigma_x;
    sigma_phi = params.sigma_phi;
    xi1       = params.xi1;
    xi2       = params.xi2;

    %% LDDMM evolution and volume computation

    x = zeros(size(xbt));
    V = zeros(Np, 1);

    xref = xbt(:,:,iref);

    for i = 1:Np
        x(:,:,i) = lddmm_evolve(xref, cp, alpha(:,:,i), sig, Nt);

        G = triangulation(top.ConnectivityList, x(:,:,i));
        V(i) = stlVolume(G.Points', G.ConnectivityList');
    end

    V = V * 1e-3; % mm^3 -> mL

    %% Compute dV/dt

    dt = T / Np;

    dVdt = zeros(Np, 1);
    dVdt(2:end-1) = (V(3:end) - V(1:end-2)) / (2*dt);
    dVdt(1)       = (V(2) - V(end))       / (2*dt);
    dVdt(end)     = (V(1) - V(end-1))     / (2*dt);

    %% Boundary-motion term

    if isfield(Qterms, 'MV')
        Q_MV = Qterms.MV(:);

        if numel(Q_MV) ~= Np
            error('Qterms.MV has %d entries; expected %d.', numel(Q_MV), Np);
        end
    else
        Q_MV = zeros(Np, 1);
    end

    %% Flow term

    flux_closed = dVdt + Q_MV;

    flux_open = qt(:,1) + qt(:,2) + qt(:,3) + qt(:,4) - qt(:,5);

    epsFlux = 1e-12;
    fluxScale = max(sqrt(mean(flux_open.^2)), epsFlux);

    rel_flux_res = (flux_closed - flux_open) ./ fluxScale;
    flow_term = mean(rel_flux_res.^2);

    %% Anatomical term

    err = zeros(Np, 1);

    for i = 1:Np
        diff_i = xbt(:,:,i) - x(:,:,i);
        err(i) = norm(diff_i, 'fro')^2;
    end

    anatomy_term = mean(err);

    %% Final objective

    f = (xi1/(2*sigma_x^2))   * anatomy_term + ...
        (xi2/(2*sigma_phi^2)) * flow_term;

    if ~isfinite(f)
        f = 1e20;
    end
end