function oracle = matlabMexOracle()
%MATLABMEXORACLE Load the test helper without changing Python's search path.
persistent functions
if isempty(functions)
    path = fullfile(fileparts(mfilename('fullpath')), 'matlab_mex_oracle.py');
    spec = py.importlib.util.spec_from_file_location('matlab_mex_oracle', path);
    module = py.importlib.util.module_from_spec(spec);
    spec.loader.exec_module(module);
    names = ["rectangular_current_volume", "bem_matvec", "peec_matvec", ...
        "hdiv_cloud_field", "hdiv_tet_field", "sibc_values", "hybrid_dense", ...
        "energy_stop", "boundary_forms", "proton_properties", ...
        "beam_uniform_field_state", "charge_gram"];
    for name = names
        callable = py.getattr(module, char(name));
        functions.(name) = @(varargin) py.operator.call(callable, varargin{:});
    end
end
oracle = functions;
end
