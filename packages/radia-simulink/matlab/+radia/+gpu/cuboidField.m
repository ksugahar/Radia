function [field, info] = cuboidField(boxes, fieldType, points, options)
%CUBOIDFIELD Evaluate exterior magnetic flux density [T] from fixed cuboids.
% Each box row contains center [m], full lengths [m], and M [A/m].
arguments
    boxes (:,9) double {mustBeReal,mustBeFinite,mustBeNonempty}
    fieldType (1,1) string {mustBeMember(fieldType,"b")}
    points (:,3) double {mustBeReal,mustBeFinite,mustBeNonempty}
    options.Backend (1,1) string {mustBeMember(options.Backend,["cpu","gpu"])}
end
for i = 1:size(boxes,1)
    box = boxes(i,:);
    assert(all(box(4:6)>0), 'radia:fld:Dimensions', 'Cuboid lengths must be positive.');
    inside = all(abs(points-box(1:3))<=box(4:6)/2,2);
    assert(~any(inside), 'radia:fld:Exterior', 'Observation points must be strictly exterior to every cuboid.');
end
if options.Backend == "cpu"
    field = radia_mex('radia.gpu.cuboidField','cpu',boxes,points);
    info = struct('backend',"cpu",'threads',1,'far_pairs',0);
else
    [sources, charges] = surfaceSamples(boxes);
    assert(~isempty(charges), 'radia:fld:EmptySources', 'CUDA Fld requires a nonzero magnetization.');
    order = 8;
    separation = 3;
    leafCapacity = 64;
    context = radia.gpu.LaplaceFMM(sources,points,Order=order,Separation=separation,LeafCapacity=leafCapacity);
    cleanup = onCleanup(@()delete(context));
    [field, info] = radia.gpu.fieldCloudFMM(context,gpuArray(charges));
    field = gather(field)*1e-7; % mu0/(4*pi); exterior B=mu0 H.
    info.backend = "gpu";
    info.order = order;
    info.separation = separation;
    info.leaf_capacity = leafCapacity;
end
end

function [sources, charges] = surfaceSamples(boxes)
% Tensor-product 32-point Gauss-Legendre rule on each charged face.
n = 32;
j = (1:n-1)';
offDiagonal = j./sqrt(4*j.^2-1);
[v, nodes] = eig(diag(offDiagonal,1)+diag(offDiagonal,-1),'vector');
[nodes, permutation] = sort(nodes);
weights = 2*v(1,permutation).^2;
[u,w] = ndgrid(nodes,nodes);
coordinates = [u(:),w(:)];
weights = reshape(weights'*weights,[],1);
sampleCount = 2*n*n*nnz(boxes(:,7:9));
sources = zeros(sampleCount,3);
charges = zeros(sampleCount,1);
next = 1;
for box = boxes'
    center = box(1:3)';
    half = box(4:6)'/2;
    for axis = find(box(7:9)~=0)'
        tangential = setdiff(1:3,axis,'stable');
        for side = [-1,1]
            rows = next:next+n*n-1;
            sources(rows,axis) = center(axis)+side*half(axis);
            sources(rows,tangential) = center(tangential)+coordinates.*half(tangential);
            charges(rows) = side*box(6+axis)*prod(half(tangential))*weights;
            next = next+n*n;
        end
    end
end
end
