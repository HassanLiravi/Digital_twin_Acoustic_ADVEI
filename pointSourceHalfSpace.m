function [p, dpdn] = pointSourceHalfSpace(points, source, k, strength, groundReflection, normals)
%POINTSOURCEHALFSPACE Field of a point source above the ground plane z = 0.
%
%   p = pointSourceHalfSpace(points, source, k, strength, groundReflection)
%   [p, dpdn] = pointSourceHalfSpace(..., normals)
%
%   Inputs
%     points            Evaluation points, N x 3
%     source            Source position, 1 x 3
%     k                 Wavenumbers [rad/m], NF values
%     strength          Monopole strength
%     groundReflection  Pressure reflection coefficient of the ground
%                       (1 = rigid), applied to the image source
%     normals           Unit normals at the points, N x 3 (only for dpdn)
%
%   Outputs
%     p                 Pressure, N x NF
%     dpdn              Normal derivative of the pressure, N x NF

k = k(:).';
toDirect = points - source;
toImage = points - source.*[1, 1, -1];
rDirect = sqrt(sum(toDirect.^2, 2));
rImage = sqrt(sum(toImage.^2, 2));

pDirect = strength/(4*pi) * exp(1i*rDirect*k)./rDirect;
pImage = groundReflection * strength/(4*pi) * exp(1i*rImage*k)./rImage;
p = pDirect + pImage;

if nargout > 1
    drdnDirect = sum(toDirect.*normals, 2)./rDirect;
    drdnImage = sum(toImage.*normals, 2)./rImage;
    dpdn = (1i*k - 1./rDirect).*pDirect.*drdnDirect ...
         + (1i*k - 1./rImage).*pImage.*drdnImage;
end
end
