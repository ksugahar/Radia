function ObjSetM(object, magnetization)
%OBJSETM Set the magnetization of a Radia object.

radia.internal.callMex( ...
    'radia.ObjSetM', object, double(magnetization));
end
