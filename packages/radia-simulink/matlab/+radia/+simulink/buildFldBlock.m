function blockPath = buildFldBlock(model, options)
%BUILDFLDBLOCK Add the exterior cuboid Radia Fld block.
arguments
    model (1,1) string
    options.Backend (1,1) string {mustBeMember(options.Backend,["cpu","gpu"])}
    options.BoxesExpression (1,1) string = "radiaFldBoxes"
    options.PointsExpression (1,1) string = "radiaFldPoints"
    options.SampleTime_s (1,1) double {mustBeFinite,mustBePositive} = 1e-3
end
if ~bdIsLoaded(model), new_system(model); end
blockPath = model+"/Radia Fld";
parameters = sprintf('%s,%s,''%s'',%.17g',options.BoxesExpression, ...
    options.PointsExpression,options.Backend,options.SampleTime_s);
add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function',char(blockPath), ...
    'FunctionName','radia_fld_sfun','Parameters',parameters);
mask = Simulink.Mask.create(blockPath);
mask.Description = 'Exterior magnetic flux density from uniformly magnetized cuboids.';
mask.Display = sprintf('disp(''Radia Fld (%s)'')',upper(options.Backend));
end
