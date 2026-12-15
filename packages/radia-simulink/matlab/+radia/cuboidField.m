function [field, info] = cuboidField(boxes, points)
%CUBOIDFIELD Evaluate exterior magnetic flux density [T] on the CPU.
% Each box row contains center [m], full lengths [m], and M [A/m].
arguments
    boxes (:,9) double {mustBeReal,mustBeFinite,mustBeNonempty}
    points (:,3) double {mustBeReal,mustBeFinite,mustBeNonempty}
end
field = radia_mex('radia.cuboidField','cpu',boxes,points);
info = struct('backend',"cpu",'threads',1,'far_pairs',0);
end
