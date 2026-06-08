function V = deriveV(X, dt)
%DERIVEV Compute temporal velocity using circular central differences.
%
% Inputs:
%   X  : positions, size N x 3 x Nt
%   dt : time step
%
% Output:
%   V  : velocities, size N x 3 x Nt

    Nt = size(X, 3);
    V = zeros(size(X));

    for i = 1:Nt
        im1 = mod(i - 2, Nt) + 1;
        ip1 = mod(i, Nt) + 1;

        V(:,:,i) = (X(:,:,ip1) - X(:,:,im1)) / (2 * dt);
    end
end