function d2 = varifold_distance_squared(M1, M2, sigmaW, blockSize)
%VARIFOLD_DISTANCE_SQUARED Compute squared varifold distance between meshes.
%
% Inputs:
%   M1, M2    : meshes with fields Points and ConnectivityList
%   sigmaW    : varifold kernel width
%   blockSize : block size for memory-efficient inner products
%
% Output:
%   d2 : squared varifold distance

    [C1, N1, A1] = face_centers_normals_areas(M1.Points, M1.ConnectivityList);
    [C2, N2, A2] = face_centers_normals_areas(M2.Points, M2.ConnectivityList);

    U1 = N1 ./ max(vecnorm(N1, 2, 2), eps);
    U2 = N2 ./ max(vecnorm(N2, 2, 2), eps);

    self1 = varifold_inner_product_blockwise(C1, U1, A1, C1, U1, A1, sigmaW, blockSize);
    self2 = varifold_inner_product_blockwise(C2, U2, A2, C2, U2, A2, sigmaW, blockSize);
    cross = varifold_inner_product_blockwise(C1, U1, A1, C2, U2, A2, sigmaW, blockSize);

    d2 = self1 + self2 - 2 * cross;

    % Remove tiny negative values caused by floating-point roundoff.
    if d2 < 0 && abs(d2) < 1e-10
        d2 = 0;
    end
end