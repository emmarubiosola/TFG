function val = varifold_inner_product_blockwise(C1, U1, A1, C2, U2, A2, sigmaW, blockSize)
%VARIFOLD_INNER_PRODUCT_BLOCKWISE Compute varifold inner product in blocks.
%
% Inputs:
%   C1, C2 : face centers
%   U1, U2 : unit normals
%   A1, A2 : face areas
%   sigmaW : varifold kernel width
%   blockSize : number of faces per block
%
% Output:
%   val : blockwise varifold inner product

    if nargin < 8 || isempty(blockSize)
        blockSize = 1000;
    end

    n1 = size(C1, 1);
    n2 = size(C2, 1);

    val = 0;

    for iStart = 1:blockSize:n1
        iEnd = min(iStart + blockSize - 1, n1);

        Xi = C1(iStart:iEnd, :);
        Ui = U1(iStart:iEnd, :);
        Ai = A1(iStart:iEnd);

        for jStart = 1:blockSize:n2
            jEnd = min(jStart + blockSize - 1, n2);

            Xj = C2(jStart:jEnd, :);
            Uj = U2(jStart:jEnd, :);
            Aj = A2(jStart:jEnd);

            XX = sum(Xi.^2, 2);
            YY = sum(Xj.^2, 2)';

            D2 = XX + YY - 2 * (Xi * Xj');
            K = exp(-D2 / sigmaW^2);

            G = (Ui * Uj').^2;
            W = Ai * Aj';

            val = val + sum(sum(K .* G .* W));
        end
    end
end