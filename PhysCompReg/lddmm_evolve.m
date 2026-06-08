function T = lddmm_evolve(S, cp0, alpha0, sig, Nt)
%LDDMM_EVOLVE Deform a point cloud using LDDMM.
%
% Inputs:
%   S      : source point cloud, size N x 3
%   cp0    : initial control points, size Nc x 3
%   alpha0 : initial momenta, size Nc x 3
%   sig    : deformation kernel width
%   Nt     : number of time steps
%
% Output:
%   T      : deformed point cloud, size N x 3

    Nc = size(cp0, 1);

    cp = cp0;
    alpha = alpha0;
    T = S;

    time = linspace(0, 1, Nt);
    dt = time(2) - time(1);

    for n = 1:Nt-1 %#ok<NASGU>

        % Update control points and momenta.
        sum_cp = 0;
        sum_al = 0;

        for p = 1:Nc
            Kcp = exp(-vecnorm(cp - cp(p,:), 2, 2).^2 / sig^2);

            sum_cp = sum_cp + Kcp .* alpha(p,:);

            sum_al = sum_al + ...
                2 * dot(alpha, repmat(alpha(p,:), Nc, 1), 2) .* ...
                Kcp .* (cp - cp(p,:)) / sig^2;
        end

        % Update source points.
        sum_x = 0;

        for p = 1:Nc
            Kx = exp(-vecnorm(T - cp(p,:), 2, 2).^2 / sig^2);
            sum_x = sum_x + Kx .* alpha(p,:);
        end

        cp = cp + sum_cp * dt;
        alpha = alpha + sum_al * dt;
        T = T + sum_x * dt;
    end
end