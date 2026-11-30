function [B, H, A] = sphericalMagnetField(center, diameter, magnetization, points)
%SPHERICALMAGNETFIELD SI fields of a uniformly magnetized sphere.
% Inputs are metres and A/m. At the surface use the exterior solution.
arguments
    center (1,3) double {mustBeReal,mustBeFinite}
    diameter (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    magnetization (1,3) double {mustBeReal,mustBeFinite}
    points (:,3) double {mustBeReal,mustBeFinite}
end
mu0 = 4*pi*1e-7;
radius = diameter/2;
displacement = points-center;
distance = vecnorm(displacement,2,2);
inside = distance < radius;
outside = ~inside;
polarization = mu0*magnetization;
B = zeros(size(points));
B(inside,:) = repmat(2*polarization/3,nnz(inside),1);
direction = displacement(outside,:)./distance(outside);
B(outside,:) = ((radius./distance(outside)).^3/3).* ...
    (3*(direction*polarization.').*direction-polarization);
H = B/mu0;
H(inside,:) = H(inside,:)-magnetization;
factor = ones(size(distance));
factor(outside) = (radius./distance(outside)).^3;
factor(outside & distance<1e-15) = 0;
A = (mu0/3)*factor.*cross(repmat(magnetization,size(points,1),1),displacement,2);
end
