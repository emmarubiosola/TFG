function [C, N, A] = face_centers_normals_areas(P, F)
%FACE_CENTERS_NORMALS_AREAS Compute face centers, oriented area vectors and areas.
%
% Inputs:
%   P : vertex coordinates, size Nv x 3
%   F : triangle connectivity, size Nel x 3
%
% Outputs:
%   C : face centers, size Nel x 3
%   N : oriented area vectors, size Nel x 3
%   A : triangle areas, size Nel x 1

    P1 = P(F(:,1), :);
    P2 = P(F(:,2), :);
    P3 = P(F(:,3), :);

    C = (P1 + P2 + P3) / 3;

    N = 0.5 * cross(P2 - P1, P3 - P1, 2);
    A = vecnorm(N, 2, 2);
end