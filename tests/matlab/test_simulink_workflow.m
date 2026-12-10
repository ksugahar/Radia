function tests = test_simulink_workflow
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testDir = fileparts(mfilename("fullpath"));
repoRoot = fileparts(fileparts(testDir));
addpath(fullfile(repoRoot, "packages", "radia-simulink", "matlab"));
testCase.TestData.RepoRoot = string(repoRoot);
scratch = string(getenv("RADIA_TEMP_ROOT"));
if strlength(scratch) == 0
    if ispc, scratch = "C:\temp"; else, scratch = string(tempdir); end
end
if ~isfolder(scratch), mkdir(scratch); end
root = string(tempname(scratch));
mkdir(root);
testCase.TestData.ScratchRoot = root;
testCase.addTeardown(@() rmdir(root, "s"));
end

function testOptimizationAdapter(testCase)
objective = @(x) (x(1) - 2)^2 + (x(2) + 1)^2;
result = radia.simulink.optimizeIH( ...
    objective, [0, 0], [-3, -3], [3, 3], ...
    UseFmincon=false, Display="off", MaxIterations=200);
verifyEqual(testCase, result.schema, "radia.ih.simulink.optimization.v1");
verifyLessThan(testCase, norm(result.x - [2, -1]), 1e-3);
verifyLessThan(testCase, result.objective_value, 1e-6);
end

function testAdjointTopologyOptimizationBlock(testCase)
hasSimulink = exist("new_system", "file") == 2 || ...
    exist("new_system", "builtin") == 5;
if ~hasSimulink
    testCase.assumeFail("Simulink is not installed on this MATLAB runtime.");
    return
end

runner = radia.topopt.makeAdjointDemoRunner();
modelName = "radia_adjoint_topopt_test";
cleanup = onCleanup(@() cleanupAdjointModel(modelName));
blockPath = radia.simulink.buildAdjointOptimizationBlock(modelName, ...
    Runner=runner,Solver="mma",Save=false);
add_block("simulink/Sources/Constant",modelName + "/Start", ...
    Value="1");
signalNames = ["Objective","Status","Iterations","Design"];
variables = ["objective_signal","status_signal", ...
    "iterations_signal","design_signal"];
for index = 1:numel(signalNames)
    add_block("simulink/Sinks/To Workspace", ...
        modelName + "/" + signalNames(index), ...
        VariableName=variables(index),SaveFormat="Array");
    add_line(modelName, ...
        "Adjoint Topology Optimization/" + index, ...
        signalNames(index) + "/1");
end
add_line(modelName,"Start/1","Adjoint Topology Optimization/1");
set_param(modelName,"StopTime","0.2","Solver","FixedStepDiscrete", ...
    "FixedStep","0.1","ReturnWorkspaceOutputs","on");
simulation = sim(modelName);

objectiveSignal = simulation.get("objective_signal");
statusSignal = simulation.get("status_signal");
iterationsSignal = simulation.get("iterations_signal");
designSignal = simulation.get("design_signal");
verifyEqual(testCase,size(objectiveSignal,2),1);
verifyEqual(testCase,size(statusSignal,2),1);
verifyEqual(testCase,size(iterationsSignal,2),1);
verifyEqual(testCase,size(designSignal,2),2);
if hasOptimizationToolbox()
    verifyEqual(testCase,statusSignal(end),2);
    verifyTrue(testCase,runner.Result.converged,runner.Result.output.message);
    verifyLessThan(testCase,runner.Result.objective,0.006);
    verifyLessThanOrEqual(testCase,max(runner.Result.constraints),1e-6);
    verifyEqual(testCase,objectiveSignal(end),runner.Result.objective, ...
        "AbsTol",1e-12);
    verifyEqual(testCase,designSignal(end,:).',runner.Result.design, ...
        "AbsTol",1e-12);
    verifyEqual(testCase,iterationsSignal(end),height(runner.Result.history)-1);
else
    verifyEqual(testCase,statusSignal(end),-1);
    verifyTrue(testCase,isnan(objectiveSignal(end)));
    verifyEqual(testCase,iterationsSignal(end),0);
    verifyEqual(testCase,designSignal(end,:).',runner.InitialDesign, ...
        "AbsTol",0);
end
verifyEqual(testCase,string(get_param(blockPath,"FunctionName")), ...
    "radia_adjoint_optimization_sfun");
clear cleanup
cleanupAdjointModel(modelName);
end

function available = hasOptimizationToolbox()
available = ~isempty(ver("optim")) && ...
    license("test","Optimization_Toolbox") && ...
    exist("fmincon","file") == 2;
end

function testTeam28LiftLUTAndSimulinkBlock(testCase)
lut = radia.simulink.makeTeam28LiftLUT();
[force_N, lift_N, slope_N_per_m] = radia.simulink.evaluateTeam28LiftForce( ...
    lut, 0.0, 20.0);
verifyEqual(testCase, lut.schema, "radia.team28.lift_lut.v1");
verifyEqual(testCase, lut.frequency_Hz, 50.0);
verifyTrue(testCase, lut.source_validation_passed);
sweep = jsondecode(fileread(fullfile(testCase.TestData.RepoRoot, ...
    "validation_test", "maglev", "team28_axisym_fem_height_sweep.json")));
verifyEqual(testCase, lift_N, sweep.upward_physical_N(sweep.dZ_mm == 0), ...
    "AbsTol", 1e-12);
verifyEqual(testCase, force_N, -lift_N, "AbsTol", 1e-12);
verifyGreaterThan(testCase, slope_N_per_m, 0);

quarterForce = radia.simulink.evaluateTeam28LiftForce(lut, 0.0, 10.0);
verifyEqual(testCase, quarterForce, force_N / 4, "AbsTol", 1e-12);

hasSimulink = exist("new_system", "file") == 2 || ...
    exist("new_system", "builtin") == 5;
if ~hasSimulink
    return
end
modelName = "radia_team28_lift_test";
cleanup = onCleanup(@() closeIfLoaded(modelName));
radia.simulink.buildTeam28LiftModel(modelName, lut, ...
    SampleTime_s=0.1, StopTime_s=0.2, Save=false, Open=false);
set_param(modelName, "SimulationCommand", "update");
time_s = (0:0.1:0.2).';
inputData = [time_s, zeros(size(time_s)), 20 * ones(size(time_s))];
assignin("base", "radia_team28_lift_input", inputData);
set_param(modelName, "LoadExternalInput", "on", ...
    "ExternalInput", "radia_team28_lift_input", ...
    "SaveOutput", "on", "OutputSaveName", "yout");
simOut = sim(modelName, "ReturnWorkspaceOutputs", "on");
dataset = simOut.get("yout");
forceSignal = dataset.getElement(1);
verifyEqual(testCase, forceSignal.Values.Data(end), force_N, "AbsTol", 1e-12);
clear cleanup
closeIfLoaded(modelName);
end

function testNativeMexHCurlStateSpaceSimulinkBlock(testCase)
hasSimulink = exist("new_system", "file") == 2 || ...
    exist("new_system", "builtin") == 5;
if ~hasSimulink
    testCase.assumeFail("Simulink is not installed on this MATLAB runtime.");
    return
end

stateModel = radia.simulink.makeHCurlEddyFosterModel( ...
    [0.5; 2.0], [1.0; 0.5], SampleTime_s=0.01);
modelName = "radia_hcurl_native_mex_test";
cleanup = onCleanup(@() closeIfLoaded(modelName));
radia.simulink.buildHCurlEddyFosterModel(modelName, stateModel, ...
    Block="radia-mex", StopTime_s=0.02, Save=false, Open=false);
set_param(modelName, "SimulationCommand", "update");
time_s = (0:0.01:0.02).';
assignin("base", "radia_hcurl_native_mex_input", [time_s, ones(size(time_s))]);
set_param(modelName, "LoadExternalInput", "on", ...
    "ExternalInput", "radia_hcurl_native_mex_input", ...
    "SaveOutput", "on", "OutputSaveName", "yout");
simOut = sim(modelName, "ReturnWorkspaceOutputs", "on");
dataset = simOut.get("yout");
responseSignal = dataset.getElement(1);
expectedState = stateModel.Bd + stateModel.Ad * stateModel.Bd;
verifyEqual(testCase, responseSignal.Values.Data(end), ...
    stateModel.Cd * expectedState, "AbsTol", 1e-12);
clear cleanup
closeIfLoaded(modelName);
end

function testHCurlEddyFosterStateSpaceAndHarmonicSolve(testCase)
% The Foster modes of an independent R/L/P model reproduce its dense solve.
R = [2.0, 0.1; 0.1, 1.0];
L = [3.0, 0.2; 0.2, 2.0];
P = [1.0; 0.5];
[V, Lambda] = eig(R, L);
V = V ./ sqrt(diag(V.' * L * V)).';
model = radia.simulink.makeHCurlEddyFosterModel( ...
    diag(Lambda), V.' * P, SampleTime_s=0.01);
verifyEqual(testCase, model.schema, "radia.hcurl.eddy_foster.state_space.v1");
verifyTrue(testCase, model.passive);
verifyEqual(testCase, size(model.A), [2, 2]);
verifyEqual(testCase, size(model.C), [1, 2]);
continuous = expm([model.A, model.B; zeros(1, 3)] * model.sample_time_s);
verifyEqual(testCase, model.Ad, continuous(1:2, 1:2), "AbsTol", 1e-14);
verifyEqual(testCase, model.Bd, continuous(1:2, 3), "AbsTol", 1e-14);

frequency_Hz = 50.0;
z = radia.simulink.solveHCurlEddyFosterHarmonic(model, frequency_Hz, 2.0);
s = 1i * 2.0 * pi * frequency_Hz;
reference = (R + s * L) \ (-s * P * 2.0);
verifyEqual(testCase, V * z, reference, "AbsTol", 1e-12);

hasSimulink = exist("new_system", "file") == 2 || ...
    exist("new_system", "builtin") == 5;
if ~hasSimulink
    return
end
modelName = "radia_hcurl_eddy_foster_test";
cleanup = onCleanup(@() closeIfLoaded(modelName));
radia.simulink.buildHCurlEddyFosterModel(modelName, model, ...
    StopTime_s=0.02, Save=false, Open=false);
set_param(modelName, "SimulationCommand", "update");
time_s = (0:0.01:0.02).';
inputData = [time_s, ones(size(time_s))];
assignin("base", "radia_hcurl_eddy_foster_input", inputData);
set_param(modelName, "LoadExternalInput", "on", ...
    "ExternalInput", "radia_hcurl_eddy_foster_input", ...
    "SaveOutput", "on", "OutputSaveName", "yout");
simOut = sim(modelName, "ReturnWorkspaceOutputs", "on");
dataset = simOut.get("yout");
responseSignal = dataset.getElement(1);
expectedState = model.Bd + model.Ad * model.Bd;
verifyEqual(testCase, responseSignal.Values.Data(end), ...
    model.Cd * expectedState, "AbsTol", 1e-12);
clear cleanup
closeIfLoaded(modelName);
end

function testHCurlEddyFosterExchangeLoadAndForce(testCase)
payload = struct( ...
    "schema", "radia.hcurl.eddy_foster.exchange.v1", ...
    "state_order", 2, ...
    "port_count", 1, ...
    "sample_time_s", 0.01, ...
    "has_sibc_termination", false, ...
    "decay_rates", familyArray(2, [2.0, 7.0]), ...
    "arrays", struct( ...
        "modal_port_rhs", familyArray([2, 1], [1, 0.5]), ...
        "modal_force_operator", familyArray([3, 2, 1], [1, 2, 3, 4, 5, 6])), ...
    "metadata", struct("frequency_hz", 50));
fileName = fullfile(tempdir, "radia_hcurl_foster_exchange_test.json");
cleanup = onCleanup(@() deleteIfExists(fileName));
fid = fopen(fileName, "w");
fwrite(fid, jsonencode(payload), "char");
fclose(fid);

model = radia.simulink.loadHCurlEddyFosterModel(fileName);
verifyEqual(testCase, model.exchange_schema, ...
    "radia.hcurl.eddy_foster.exchange.v1");
verifyEqual(testCase, model.decay_rates, [2.0; 7.0], "AbsTol", 0);
verifyEqual(testCase, model.modal_port_rhs, [1; 0.5], "AbsTol", 0);
verifyEqual(testCase, model.metadata.frequency_hz, 50);
force_N = radia.simulink.evaluateHCurlEddyFosterForce(model, [2; 3], 4);
verifyEqual(testCase, force_N, [16; 36; 56], "AbsTol", 1e-12);
clear cleanup
deleteIfExists(fileName);
end

function testHCurlEddyFosterHeightFamilyAndMovingBlock(testCase)
payload = struct( ...
    "schema", "radia.hcurl.eddy_foster.family.v1", ...
    "shared_modes", true, ...
    "sample_time_s", 0.01, ...
    "state_order", 1, ...
    "port_count", 1, ...
    "decay_rates", familyArray(1, 2.0), ...
    "snapshots", [makeFamilySnapshot(-1.0, 1.0, [1; 2; 3]), ...
        makeFamilySnapshot(1.0, 3.0, [3; 4; 5])], ...
    "metadata", struct("frequency_hz", 50));
fileName = fullfile(tempdir, "radia_hcurl_foster_family_test.json");
cleanupFile = onCleanup(@() deleteIfExists(fileName));
fid = fopen(fileName, "w");
fwrite(fid, jsonencode(payload), "char");
fclose(fid);

family = radia.simulink.loadHCurlEddyFosterFamily(fileName);
verifyEqual(testCase, family.snapshot_count, 2);
verifyEqual(testCase, family.positions_m, [-1; 1], "AbsTol", 0);
mid = radia.simulink.interpolateHCurlEddyFosterFamily(family, 0.0);
verifyEqual(testCase, mid.modal_port_rhs, 2.0, "AbsTol", 1e-12);
verifyEqual(testCase, mid.Ad, exp(-2.0 * 0.01), "AbsTol", 1e-15);
verifyEqual(testCase, mid.force_operator, [2; 3; 4], "AbsTol", 1e-12);
force_N = radia.simulink.evaluateHCurlEddyFosterForce(mid, 2.0, 4.0);
verifyEqual(testCase, force_N, [8; 12; 16], "AbsTol", 1e-12);
verifyError(testCase, ...
    @() radia.simulink.interpolateHCurlEddyFosterFamily(family, 2.0), ...
    "radia:simulink:HCurlFosterExtrapolation");

hasSimulink = exist("new_system", "file") == 2 || ...
    exist("new_system", "builtin") == 5;
if hasSimulink
    modelName = "radia_hcurl_eddy_foster_family_test";
    cleanupModel = onCleanup(@() closeIfLoaded(modelName));
    radia.simulink.buildHCurlEddyFosterFamilyModel(modelName, family, ...
        StopTime_s=0.02, Save=false, Open=false);
    set_param(modelName, "SimulationCommand", "update");
    verifyTrue(testCase, bdIsLoaded(modelName));
    clear cleanupModel
    closeIfLoaded(modelName);
end
clear cleanupFile
deleteIfExists(fileName);
end

function testNativePeriodicMotorAngleFamilyBlock(testCase)
grid = [0; pi];
A = reshape([1.0, 0.5], 1, 1, 2);
B = reshape([1.0, 3.0], 1, 1, 2);
C = reshape([1.0, 3.0], 1, 1, 2);
D = zeros(1, 1, 2);
Q = reshape([2.0, 4.0], 1, 1, 2);
R = reshape([1.0, 2.0], 1, 1, 2);
S = reshape([0.0, 2.0], 1, 1, 2);
family = radia.simulink.makeMotorAngleFamily( ...
    grid, A, B, C, D, Q, R, S, 2.0, ...
    Period_rad=2*pi, SampleTime_s=0.01);
verifyEqual(testCase, family.schema, "radia.motor.periodic-angle-family.v1");
verifyEqual(testCase, family.backend, "native-mex-periodic-interpolation");
verifyEqual(testCase, family.output_count, 2);

hasSimulink = exist("new_system", "file") == 2 || ...
    exist("new_system", "builtin") == 5;
if ~hasSimulink
    return
end
modelName = "radia_motor_angle_family_test";
cleanup = onCleanup(@() closeIfLoaded(modelName));
radia.simulink.buildMotorAngleFamilyModel(modelName, family, ...
    StopTime_s=0.02, Save=false, Open=false);
set_param(modelName, "SimulationCommand", "update");
block = modelName + "/MotorAngleFamily";
verifyEqual(testCase, string(get_param(block, "FunctionName")), ...
    "radia_motor_angle_family_mex_sfunction");
workspace = get_param(modelName, "ModelWorkspace");
contract = getVariable(workspace, "radia_motor_angle_family_contract");
verifyFalse(testCase, contract.python_per_step);
verifyFalse(testCase, contract.matlab_matrix_algebra_per_step);

time = (0:family.sample_time_s:0.02).';
inputs = Simulink.SimulationData.Dataset;
inputs = inputs.addElement(timeseries( ...
    repmat(pi/2, numel(time), 1), time), "mechanical_angle_rad");
inputs = inputs.addElement(timeseries( ...
    repmat(3.0, numel(time), 1), time), "model_inputs");
simulation = Simulink.SimulationInput(char(modelName));
simulation = simulation.setExternalInput(inputs);
simulation = simulation.setModelParameter( ...
    "SaveOutput", "on", "OutputSaveName", "yout");
simulationOutput = sim(simulation);
logged = simulationOutput.get("yout").getElement(1).Values.Data;
expected = [ ...
    4.0, 19.5; ...
    15.0, 122.625; ...
    23.25, 259.5234375];
verifyEqual(testCase, logged, expected, "AbsTol", 1e-10);
clear cleanup
closeIfLoaded(modelName);
end

function snapshot = makeFamilySnapshot(height_m, modal_port, force_operator)
snapshot = struct( ...
    "height_m", height_m, ...
    "arrays", struct( ...
        "modal_port_rhs", familyArray([1, 1], modal_port), ...
        "modal_force_operator", familyArray([3, 1, 1], force_operator)), ...
    "metadata", struct("height_offset_m", height_m), ...
    "state_order", 1, ...
    "port_count", 1, ...
    "sample_time_s", 0.01);
end

function encoded = familyArray(shape, values)
encoded = struct("shape", shape, "values", values(:).');
end

function closeIfLoaded(modelName)
if bdIsLoaded(modelName)
    close_system(modelName, 0);
end
end

function deleteIfExists(fileName)
if isfile(fileName)
    delete(fileName);
end
end

function cleanupAdjointModel(modelName)
closeIfLoaded(modelName);
evalin("base","clear radia_adjoint_runner");
end
