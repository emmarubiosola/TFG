function area = getArea(ver, tri)
%GETAREA Compute triangle areas.
%
% Inputs:
%   ver  : vertex coordinates, size Nv x 3
%   tri  : triangle connectivity, size Nel x 3
%
% Output:
%   area : triangle areas, size Nel x 1

    a = ver(tri(:,1), :);
    b = ver(tri(:,2), :);
    c = ver(tri(:,3), :);

    fn = cross(b - a, c - a, 2);

    area = 0.5 * vecnorm(fn, 2, 2);
end