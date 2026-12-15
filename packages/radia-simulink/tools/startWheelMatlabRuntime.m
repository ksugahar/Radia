function environment = startWheelMatlabRuntime(python)
%STARTWHEELMATLABRUNTIME Load the selected wheel runtime before the MEX.
arguments
    python (1,1) string
end
assert(isfile(python), 'radia:toolbox:WheelPython', ...
    'The isolated wheel Python executable is required.');
environment = pyenv;
if environment.Status == "NotLoaded"
    environment = pyenv(Version=python, ExecutionMode="InProcess");
end
assert(environment.ExecutionMode == "InProcess" && strcmpi(environment.Executable,python), ...
    'radia:toolbox:WheelPython', 'MATLAB must use the selected wheel venv in process.');
py.importlib.import_module('ngsolve');
assert(strcmpi(string(py.sys.prefix),fileparts(fileparts(python))), ...
    'radia:toolbox:WheelPython', 'The embedded interpreter did not enter the selected venv.');
manifestPath = fullfile(fileparts(mfilename("fullpath")),"toolbox-manifest.json");
if isfile(manifestPath)
    manifest = jsondecode(fileread(manifestPath));
    metadata = py.importlib.import_module("importlib.metadata");
    assert("radia=="+string(metadata.version("radia")) == string(manifest.radia_requirement), ...
        'radia:toolbox:RadiaVersion','The toolbox requires %s.',manifest.radia_requirement);
end
% Absolute load preserves the LP64 library's own PE identity in MATLAB.
py.ctypes.WinDLL(char(fullfile(string(py.sys.prefix),"Library","bin","mkl_rt.3.dll")));
end
