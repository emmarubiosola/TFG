function K = lddmm_kernel(x, y, sigma)
%LDDMM_KERNEL Gaussian kernel used in the LDDMM framework.
%
% Inputs:
%   x, y  : points or vectors
%   sigma : kernel width
%
% Output:
%   K     : scalar kernel value

    K = exp(-norm(x - y)^2 / sigma^2);
end