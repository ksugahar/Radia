function container = ObjCnt(objects)
%OBJCNT Create a Radia container from object handles.

if isempty(objects)
    objects = uint64([]);
end
container = radia.internal.callMex('radia.ObjCnt', objects);
end
