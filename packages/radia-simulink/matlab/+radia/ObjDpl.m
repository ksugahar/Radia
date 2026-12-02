function object = ObjDpl(source, option)
%OBJDPL Duplicate a Radia object and return a new checked handle.

if nargin < 2
    option = '';
end
object = radia.internal.callMex('radia.ObjDpl', source, char(string(option)));
end
