function field = Fld(object, fieldType, points)
%FLD Evaluate the field of a native Radia object at one or more points.
% Use b, h, a, m, phi or a component such as bz. Solved HDiv-VIM results
% require a solution-aware field evaluator.
arguments
    object
    fieldType (1,1) string
    points (:,3) double {mustBeReal,mustBeFinite,mustBeNonempty}
end
if ~isa(object, 'uint64') || ~isscalar(object)
    error('radia:fld:UnsupportedObject', ...
        'Fld requires a native Radia object handle. Solved HDiv-VIM results are unsupported.');
end
field = radia.internal.callMex('radia.Fld', object, char(fieldType), points);
end
