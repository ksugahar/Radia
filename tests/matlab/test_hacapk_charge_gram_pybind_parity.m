function tests = test_hacapk_charge_gram_pybind_parity
% Compare the monopole lifecycle with the same Python native kernel.
tests = functiontests(localfunctions);
end

function testMonopoleChargeGram(testCase)
radia.setup();
centroids = [0, 0, 0; 1, 0, 0; 0, 1, 0];
measures = [0.5; 0.5; 0.5];
selfEnergy = [0.2; 0.2; 0.2];
x = [1; -2; 0.5];

before = radia.apiInfo();
manager = radia.HACApKChargeGram(centroids, measures, selfEnergy);
cleanup = onCleanup(@() delete(manager));
verifyTrue(testCase, manager.build(AcaEps=1e-10, LeafSize=2, Eta=2, ...
    MaxRank=200, PrintLevel=0));

oracle = matlabMexOracle();
reference = cell(oracle.charge_gram( ...
    py.numpy.asarray(reshape(centroids.', 1, [])), ...
    py.numpy.asarray(measures.'), py.numpy.asarray(selfEnergy.'), ...
    py.numpy.asarray(x.')));
info = manager.info();
verifyTrue(testCase, info.valid);
verifyEqual(testCase, info.n_dof, double(reference{1}));
verifyEqual(testCase, manager.entry(1, 1), double(reference{2}));
verifyEqual(testCase, manager.matvec(x), reshape(double(reference{3}), [], 1));
verifyEqual(testCase, manager.matvecTranspose(x), reshape(double(reference{4}), [], 1));
verifyEqual(testCase, manager.matvecSym(x), reshape(double(reference{5}), [], 1));

clear cleanup
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end
