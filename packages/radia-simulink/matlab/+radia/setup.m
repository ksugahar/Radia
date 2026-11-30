function info = setup(options)
%SETUP Verify the colocated native gateway and configure Simulink output.
arguments
    options.ConfigureSimulinkFileGeneration (1,1) logical = true
    options.SimulinkFileGenerationRoot (1,1) string = ""
    options.Verbose (1,1) logical = false
end
matlabDir = fileparts(fileparts(mfilename('fullpath')));
mexPath = string(which('radia_mex'));
expected = fullfile(matlabDir, "radia_mex." + mexext);
assert(isfile(expected) && strcmpi(mexPath,expected), 'radia:mex:Unavailable', ...
    'Expected the shared Radia MEX at %s, resolved %s.', expected,mexPath);
fileGeneration = struct("available",false,"changed",false,"reason","disabled");
if options.ConfigureSimulinkFileGeneration
    fileGeneration = radia.simulink.configureFileGeneration( ...
        RootDirectory=options.SimulinkFileGenerationRoot,Verbose=options.Verbose);
end
info = struct("matlab_dir",matlabDir,"mex_path",mexPath,"mex_available",true, ...
    "simulink_file_generation",fileGeneration,"configured",true);
end
