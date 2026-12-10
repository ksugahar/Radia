function tests = test_electromagnet_topology_model
%TEST_ELECTROMAGNET_TOPOLOGY_MODEL Verify the VIM density-adjoint model.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
testDirectory = fileparts(mfilename("fullpath"));
repositoryRoot = fileparts(fileparts(testDirectory));
matlabDirectory = fullfile(repositoryRoot,"packages","radia-simulink","matlab");
entries = string(strsplit(path,pathsep));
testCase.TestData.RemoveMatlabDirectory = ...
    ~any(strcmpi(entries,string(matlabDirectory)));
if testCase.TestData.RemoveMatlabDirectory
    addpath(matlabDirectory);
end
testCase.TestData.MatlabDirectory = matlabDirectory;
testCase.TestData.FileGenConfig = Simulink.fileGenControl("getConfig");
testCase.TestData.FileGenRoot = string(tempname("C:\temp"));
Simulink.fileGenControl("set", ...
    CacheFolder=fullfile(testCase.TestData.FileGenRoot,"cache"), ...
    CodeGenFolder=fullfile(testCase.TestData.FileGenRoot,"codegen"), ...
    createDir=true);
end

function teardownOnce(testCase)
Simulink.fileGenControl("setConfig", ...
    config=testCase.TestData.FileGenConfig);
if isfolder(testCase.TestData.FileGenRoot)
    rmdir(testCase.TestData.FileGenRoot,"s");
end
if testCase.TestData.RemoveMatlabDirectory
    rmpath(testCase.TestData.MatlabDirectory);
end
end

function testReferenceRunnerHasCheckedAdjointGradient(testCase)
runner = radia.topopt.makeElectromagnetReferenceRunner();
verifyEqual(testCase,string(runner.Metadata.domain), ...
    "electromagnet-topology");
verifyEqual(testCase,string(runner.Metadata.gradient), ...
    "one-state-one-adjoint");
diagnostic = radia.topopt.checkAdjointGradient( ...
    runner.InitialDesign,runner.EvaluateFcn,RelativeStep=2e-6);
verifyTrue(testCase,diagnostic.passed);
verifyLessThan(testCase,max(diagnostic.history.ObjectiveError),2e-7);
verifyLessThan(testCase,max(diagnostic.history.ConstraintError),1e-9);
end

function testReferenceRunnerOptimizesDensityAndVolume(testCase)
assumeTrue(testCase,hasOptimizationToolbox(), ...
    "Optimization Toolbox is required for MMA/SQP.");
runner = radia.topopt.makeElectromagnetReferenceRunner();
initial = runner.EvaluateFcn(runner.InitialDesign);
result = runner.run();
verifyTrue(testCase,result.converged,result.output.message);
verifyLessThan(testCase,result.objective,initial.objective);
verifyLessThanOrEqual(testCase,max(result.constraints),1e-7);
verifyGreaterThanOrEqual(testCase,min(result.design),0);
verifyLessThanOrEqual(testCase,max(result.design),1);
verifyEqual(testCase,result.evaluation.payload.volume_fraction, ...
    0.5,"AbsTol",5e-4);
end

function testReferenceRunnerSupportsSQP(testCase)
assumeTrue(testCase,hasOptimizationToolbox(), ...
    "Optimization Toolbox is required for MMA/SQP.");
runner = radia.topopt.makeElectromagnetReferenceRunner(Solver="sqp");
result = runner.run();
verifyTrue(testCase,result.converged,result.output.message);
verifyEqual(testCase,result.solver,"sqp");
verifyLessThan(testCase,result.objective,1e-7);
verifyLessThanOrEqual(testCase,max(result.constraints),1e-8);
verifyEqual(testCase,result.evaluation.payload.volume_fraction, ...
    0.5,"AbsTol",1e-8);
end

function available = hasOptimizationToolbox()
available = ~isempty(ver("optim")) && ...
    license("test","Optimization_Toolbox") && ...
    exist("fmincon","file") == 2;
end
