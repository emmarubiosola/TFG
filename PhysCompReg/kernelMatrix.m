function Km = kernelMatrix(cp, sig)
%KERNELMATRIX Build block Gaussian kernel matrix for LDDMM control points.
%
% Input:
%   cp  : control points, size Ncp x 3
%   sig : kernel width
%
% Output:
%   Km  : block kernel matrix, size 3*Ncp x 3*Ncp

    Ncp = size(cp, 1);
    Km = zeros(3*Ncp, 3*Ncp);

    for i = 1:Ncp
        rows = 3*(i-1) + (1:3);

        for j = 1:Ncp
            cols = 3*(j-1) + (1:3);

            Kij = lddmm_kernel(cp(i,:), cp(j,:), sig);
            Km(rows, cols) = Kij * eye(3);
        end
    end
end