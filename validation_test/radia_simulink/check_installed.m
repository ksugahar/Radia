function result = check_installed(payload, output, backend)
%CHECK_INSTALLED Verify installed GPU CSR PCG and Simulink lifecycle.
arguments
    payload (1,1) string
    output (1,1) string
    backend (1,1) string {mustBeMember(backend,["cpu","gpu"])} = "gpu"
end
assert(isfolder(payload));
if ~isfolder(output), mkdir(output); end
assert(startsWith(string(which('radia_mex')),payload+filesep), ...
    'Shared MEX resolved outside the installed toolbox.');
resolved = string(which('radia.gpu.csrPCG'));
assert(startsWith(resolved,payload+filesep),'Checkout shadowed installed GPU code.');
for entryPoint = ["radia.simulink.buildCudaPCGBlock","radia_simulink_pcg_sfun"]
    assert(startsWith(string(which(entryPoint)),payload+filesep),'Installed adapter resolved outside the installed toolbox.');
end
system = struct('row_pointers',int32([0;2;5;7]), ...
    'columns',int32([0;1;0;1;2;1;2]), ...
    'values',[2;-1;-1;2;-1;-1;2],'inverse_diagonal',[.5;.5;.5]);
if backend == "gpu"
radia.gpu.requireRuntime();
device = gpuDevice();
[x,info] = radia.gpu.csrPCG(gpuArray(system.row_pointers), ...
    gpuArray(system.columns),gpuArray(system.values),gpuArray([1;0;1]), ...
    gpuArray(system.inverse_diagonal),1e-12,100);
assert(norm(gather(x)-ones(3,1))<1e-12 && info.true_relative_residual<1e-12);
% A finite nonzero RHS must never be reported as the zero system.
rejectedTinyRHS = false;
try
    [~,~] = radia.gpu.csrPCG(gpuArray(int32([0;1])),gpuArray(int32(0)), ...
        gpuArray(1),gpuArray(1e-200),gpuArray(1),1e-10,100);
catch failure
    rejectedTinyRHS = contains(failure.message,'RHS norm is outside supported');
end
assert(rejectedTinyRHS,'Extreme RHS must fail explicitly rather than report false convergence.');
end
model = "radia_simulink_installed_" + backend;
assert(~bdIsLoaded(model),'Acceptance model already belongs to another operation.');
cleanup = onCleanup(@() closeOwned(model));
blockOutput = fullfile(output,'simulink');
new_system(model);
workspace = get_param(model,'ModelWorkspace');
workspace.assignin('cudaSystem',system);
radia.simulink.buildCudaPCGBlock(model,OutputDirectory=blockOutput,Backend=backend);
add_block('simulink/Sources/Constant',model+"/RHS",'Value','[1;0;1]');
add_block('simulink/Sinks/To Workspace',model+"/Solution", ...
    'VariableName','gpuSolution','SaveFormat','Array');
add_line(model,'RHS/1','CUDA PCG/1');
add_line(model,'CUDA PCG/1','Solution/1');
set_param(model,'SolverType','Fixed-step','Solver','FixedStepDiscrete', ...
    'FixedStep','0.001','StopTime','0.002','ReturnWorkspaceOutputs','on');
% Native edit/check/save/close/reopen on the exact path; never edit SLX ZIP data.
set_param(model,'SimulationCommand','update');
modelFile = fullfile(output,model+".slx");
save_system(model,modelFile); close_system(model,0); load_system(modelFile);
for index = 1:2
    simulation = sim(model);
    values = simulation.get('gpuSolution');
    assert(max(abs(values(:)-1))<1e-12);
    assert(radia.gpu.internal.systemStore('count','')==0,'GPU block leaked state.');
    evidence = jsondecode(fileread(fullfile(blockOutput,'result.json')));
    assert(string(evidence.backend)==backend && evidence.passed && evidence.calls>=3 && evidence.max_true_residual<1e-12);
end
% A failed solve must leave failure evidence and release uploaded block state.
set_param(model+"/CUDA PCG",'Parameters', ...
    sprintf('cudaSystem,1e-12,1,0.001,''%s'',''%s''',replace(blockOutput,"'","''"),backend));
failed = false;
try
    sim(model);
catch
    failed = true;
end
assert(failed,'Nonconvergence unexpectedly succeeded.');
assert(radia.gpu.internal.systemStore('count','')==0,'Failed block leaked state.');
evidence = jsondecode(fileread(fullfile(blockOutput,'result.json')));
assert(~evidence.passed);
if backend == "cpu"
    result = struct('schema','radia.cpu.simulink-csr.v1','passed',true, ...
        'simulink_repeated_runs',2,'simulink_failure_cleanup',true);
else
result = struct('schema','radia.gpu.installed-acceptance.v1','passed',true, ...
    'device',device.Name,'compute_capability',device.ComputeCapability, ...
    'gpu_total_memory_bytes',device.TotalMemory, ...
    'matlab_release',version('-release'),'cuda_residual',info.true_relative_residual, ...
    'cpu_parity',struct('csr_pcg',struct('relative_l2', ...
    norm(gather(x)-ones(3,1))/norm(ones(3,1)), ...
    'true_relative_residual',info.true_relative_residual)), ...
    'simulink_repeated_runs',2,'simulink_failure_cleanup',true);
end
file = fopen(fullfile(output,'result.json'),'w'); assert(file>=0);
fprintf(file,'%s\n',jsonencode(result)); fclose(file);
clear cleanup
end

function closeOwned(model)
if bdIsLoaded(model), close_system(model,0); end
end
