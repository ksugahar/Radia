function tests = test_beam_dynamics_mex
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
repoRoot = fileparts(fileparts(fileparts(mfilename("fullpath"))));
matlabRoot = fullfile(repoRoot,'packages','radia-simulink','matlab');
if ~contains(path,matlabRoot)
    addpath(matlabRoot);
end
testCase.TestData.ElementaryChargeC = 1.602176634e-19;
end

function testCommandsArePublished(testCase)
commands = string(radia.internal.callMex("api.commands"));
expected = ["beam.step";"beam.track"];
verifyTrue(testCase,all(ismember(expected,commands)));
end

function testReferenceParticleAndFieldSample(testCase)
assumeBeamCommands(testCase, ["beam.species.proton", "beam.species.electron", ...
    "beam.reference_particle.from_kinetic_energy_ev", "beam.field.sample"]);
species = radia.beam.proton();
reference = radia.beam.referenceParticle(species,220e6);
verifyEqual(testCase,reference.kinetic_energy_j, ...
    220e6*testCase.TestData.ElementaryChargeC,"RelTol",1e-15);
verifyEqual(testCase,reference.magnetic_rigidity_t_m, ...
    reference.momentum_kg_m_s/species.charge_c,"RelTol",1e-15);
electron = radia.beam.referenceParticle(radia.beam.electron(),1e6);
verifyLessThan(testCase,electron.magnetic_rigidity_t_m,0);

field = radia.beam.uniformField([0 0 0.7]);
sample = radia.beam.sampleField(field,[1 2 3]);
verifyEqual(testCase,sample.magnetic_t,[0 0 0.7]);
verifyEqual(testCase,sample.electric_v_m,[0 0 0]);
verifyEqual(testCase,string(sample.domain_status),"inside");
end

function testStepMatchesPython(testCase)
[species, pySpecies, beam] = protonFixture();
field = radia.beam.uniformField([0 0 0.7]);
state = radia.beam.cartesianState([0 0 0],[2e-19 0 0]);

result = radia.beam.step(species,state,field,1e-12, ...
    Stepper="classical-rk4");
verifyEqual(testCase,result.independent_after,1e-12,"AbsTol",1e-27);
verifyEqual(testCase,result.state_after.time_s,1e-12,"AbsTol",1e-27);
verifyEqual(testCase,string(result.backend),"native-cpp-mex");
fieldOracle = beam.UniformField(py.list({0.0, 0.0, 0.7}));
equation = beam.LorentzEquation(pySpecies, fieldOracle);
stateOracle = beam.CartesianState(py.list({0.0, 0.0, 0.0}), py.list({2e-19, 0.0, 0.0}));
stepper = beam.ClassicalRK4();
expected = stepper.step(equation, 0.0, stateOracle, 1e-12);
verifyEqual(testCase, result.state_after.position_m, pythonRow(expected.state_after.position_m));
verifyEqual(testCase, result.state_after.kinetic_momentum_kg_m_s, ...
    pythonRow(expected.state_after.kinetic_momentum_kg_m_s));
end

function testPathLengthRHS(testCase)
assumeBeamCommands(testCase, ["beam.species.proton", "beam.equation.rhs"]);
species = radia.beam.proton();
state = radia.beam.cartesianState([0 0 0],[0 3e-19 4e-19]);
rhs = radia.beam.lorentzRHS(species,state,radia.beam.zeroField(), ...
    Independent="path_length");
verifyEqual(testCase,rhs.dposition_m,[0 0.6 0.8],"AbsTol",1e-15);
verifyEqual(testCase,rhs.dpath_length_m,1,"AbsTol",2e-15);
bendingState = radia.beam.cartesianState([0 0 0],[2e-19 0 0]);
bendingField = radia.beam.uniformField([0 0 0.7]);
bendingRHS = radia.beam.lorentzRHS(species,bendingState,bendingField);
verifyLessThan(testCase,bendingRHS.dkinetic_momentum_kg_m_s(2),0);
end

function testBorisUniformFieldTrajectory(testCase)
[species, pySpecies, beam] = protonFixture();
field = radia.beam.uniformField([0 0 0.7]);
momentum = 3e-19;
state = radia.beam.cartesianState([0 0 0],[momentum 0 0]);
stepProbe = radia.beam.step(species,state,field,1e-15);
gamma = stepProbe.invariants_before.relativistic_gamma;
omega = species.charge_c*0.7/(gamma*species.rest_mass_kg);
period = 2*pi/omega;
trajectory = radia.beam.track( ...
    species,state,field,0,period,period/2000,MaximumSteps=2100);

finalState = trajectory.samples{end};
fieldOracle = beam.UniformField(py.list({0.0, 0.0, 0.7}));
equation = beam.LorentzEquation(pySpecies, fieldOracle);
stateOracle = beam.CartesianState(py.list({0.0, 0.0, 0.0}), py.list({momentum, 0.0, 0.0}));
plan = beam.TrackPlan();
plan.start = 0.0;
plan.stop = period;
plan.maximum_step = period/2000;
plan.maximum_steps = int32(2100);
expected = beam.Tracker(equation, beam.Boris2()).track(stateOracle, plan);
samples = expected.samples;
finalOracle = samples{end};
verifyEqual(testCase, finalState.position_m, pythonRow(finalOracle.position_m));
verifyEqual(testCase, finalState.kinetic_momentum_kg_m_s, ...
    pythonRow(finalOracle.kinetic_momentum_kg_m_s));
verifyEqual(testCase,norm(finalState.kinetic_momentum_kg_m_s),momentum, ...
    "RelTol",2e-13);
verifyLessThan(testCase,norm(finalState.position_m(1:2)),2e-5);
verifyEqual(testCase,trajectory.summary.accepted_steps,2000);
verifyTrue(testCase,trajectory.summary.momentum_conservation_applicable);
verifyLessThan(testCase, ...
    trajectory.summary.maximum_relative_momentum_error,2e-13);
verifyEqual(testCase,string(trajectory.schema), ...
    "radia.beam.trajectory.result.v1");
end

function testElectricFieldDisablesMomentumConservationMetric(testCase)
species = protonFixture();
field = radia.beam.uniformField([0 0 0],ElectricVM=[1e3 0 0]);
state = radia.beam.cartesianState([0 0 0],[1e-19 0 0]);
trajectory = radia.beam.track( ...
    species,state,field,0,1e-10,1e-11,Stepper="classical-rk4");

verifyFalse(testCase,trajectory.summary.momentum_conservation_applicable);
verifyTrue(testCase,isnan( ...
    trajectory.summary.maximum_relative_momentum_error));
end

function testInvalidStepperFailsLoudly(testCase)
species = protonFixture();
state = radia.beam.cartesianState([0 0 0],[1e-19 0 0]);
verifyError(testCase,@() radia.beam.step( ...
    species,state,radia.beam.zeroField(),1e-3,Stepper="bad"), ...
    "MATLAB:validators:mustBeMember");
end

function assumeBeamCommands(testCase, commands)
available = string(radia.internal.callMex("api.commands"));
assumeTrue(testCase, all(ismember(commands, available)));
end

function [species, native, beam] = protonFixture()
beam = py.importlib.import_module("radia.beam");
native = beam.ParticleSpecies.proton();
species = struct(charge_c=double(native.charge_c), ...
    rest_mass_kg=double(native.rest_mass_kg), name=char(native.name));
end

function row = pythonRow(vector)
row = reshape(double(py.numpy.asarray(vector)), 1, []);
end
