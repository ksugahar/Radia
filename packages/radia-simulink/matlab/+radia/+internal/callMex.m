function varargout = callMex(command, varargin)
%CALLMEX Call a CPU route through the colocated shared gateway.
radia.setup(ConfigureSimulinkFileGeneration=false);
meshLoaders = ["ngsolve.mesh.create", "ngsolve.space_info", ...
    "ngsolve.matrix_dump", "ngsolve.grid_function.create"];
if ~isempty(varargin) && any(string(command) == meshLoaders)
    radia.simulink.validateVolFiles(string(varargin{1}));
end
[varargout{1:nargout}] = radia_mex(char(command), 'cpu', varargin{:});
end
