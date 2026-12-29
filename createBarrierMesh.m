function mesh = createBarrierMesh(thickness, width, height, spacing)
%CREATEBARRIERMESH Uniform point mesh on a box-shaped barrier on the ground.
%
%   mesh = createBarrierMesh(thickness, width, height, spacing)
%
%   The barrier is centred at x = y = 0 and stands on the plane z = 0.
%   thickness (x), width (y) and height (z) must be multiples of spacing
%   [m]. Each edge point belongs to one face only.
%
%   Output struct
%     points     Point coordinates, N x 3
%     normals    Unit normals pointing INTO the barrier, N x 3
%     areas      Influence area of each point, N x 1
%     totalArea  Surface area of the barrier

d = spacing;
xEdge = thickness/2;
yEdge = width/2;

x = -xEdge:d:xEdge;
y = -yEdge:d:yEdge;
z = d:d:height;
xInner = -xEdge+d:d:xEdge-d;
yInner = -yEdge+d:d:yEdge-d;

% Each row: face points, normal pointing into the barrier
faces = {
    gridPoints(x, y, 0),            [ 0  0  1]    % bottom
    gridPoints(xInner, yEdge, z),   [ 0 -1  0]    % side, y = +width/2
    gridPoints(xEdge, y, z),        [-1  0  0]    % face, x = +thickness/2
    gridPoints(xInner, -yEdge, z),  [ 0  1  0]    % side, y = -width/2
    gridPoints(-xEdge, y, z),       [ 1  0  0]    % face, x = -thickness/2
    gridPoints(xInner, yInner, height), [0 0 -1]  % top
    };

normals = cellfun(@(p, n) repmat(n, size(p, 1), 1), ...
    faces(:, 1), faces(:, 2), 'UniformOutput', false);

mesh.points = vertcat(faces{:, 1});
mesh.normals = vertcat(normals{:});
mesh.areas = d^2 * ones(size(mesh.points, 1), 1);
mesh.totalArea = 2*(thickness*width + thickness*height + width*height);
end

% -------------------------------------------------------------------------
function points = gridPoints(x, y, z)
%GRIDPOINTS List all combinations of the given coordinates, one per row.
[X, Y, Z] = ndgrid(x, y, z);
points = [X(:), Y(:), Z(:)];
end
