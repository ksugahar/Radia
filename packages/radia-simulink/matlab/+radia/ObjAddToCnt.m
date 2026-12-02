function ObjAddToCnt(container, objects)
%OBJADDTOCNT Add checked Radia object handles to a container.

if isempty(objects)
    objects = uint64([]);
end
radia.internal.callMex('radia.ObjAddToCnt', container, objects);
end
