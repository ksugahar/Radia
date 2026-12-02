function tests = test_radia_mex_hacapk
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, false);
end

function testHACApKBEMLifecycle(testCase)
% Guards: checked lifecycle and same-kernel application against Python.
coordinates = [0, 0, 0; 1, 0, 0; 0, 1, 0];
entries = [4, 0.2, 0.1; 0.2, 3, 0.4; 0.1, 0.4, 2];
before = radia.apiInfo();
manager = radia.HACApKBEMManager(coordinates, entries);
created = radia.apiInfo();
verifyEqual(testCase, created.handle_count, before.handle_count + 1);
verifyTrue(testCase, manager.build(AcaEps=1e-10, LeafSize=2, Eta=2, ...
    MaxRank=20, PrintLevel=0));
info = manager.info();
verifyTrue(testCase, info.valid);
verifyEqual(testCase, info.n_dof, 3);
x = [1; -2; 0.5];
verifyEqual(testCase, manager.matvec(x), entries * x, "AbsTol", 1e-10);
ref = py.importlib.import_module("radia._radia_pybind");
oracle = ref.HACApKBEMManager(py.numpy.asarray(coordinates), py.numpy.asarray(entries));
verifyTrue(testCase, logical(oracle.BuildHMatrix(1e-10, int32(2), 2.0, int32(20), int32(0))));
verifyEqual(testCase, manager.matvec(x), reshape(double(oracle.MatVec(py.numpy.asarray(x.'))), [], 1));
delete(manager);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testHACApKPEECLifecycle(testCase)
% Guards: checked lifecycle and same-kernel application against Python.
centers = [0, 0, 0; 0.01, 0, 0; 0.02, 0, 0];
directions = repmat([0, 0, 1], 3, 1);
lengths = 0.1 * ones(3, 1);
widths = 1e-3 * ones(3, 1);
heights = 1e-3 * ones(3, 1);
sigmas = 5.8e7 * ones(3, 1);
before = radia.apiInfo();
manager = radia.HACApKPEECManager( ...
    centers, directions, lengths, widths, heights, sigmas);
verifyTrue(testCase, manager.build(AcaEps=1e-10, LeafSize=2, Eta=3, ...
    MaxRank=20, PrintLevel=0));
created = radia.apiInfo();
verifyEqual(testCase, created.handle_count, before.handle_count + 1);
info = manager.info();
verifyTrue(testCase, info.valid);
verifyEqual(testCase, info.n_dof, 3);
y = manager.matvec([1; -2; 0.5]);
verifySize(testCase, y, [3, 1]);
verifyTrue(testCase, all(isfinite(y)));
verifyGreaterThan(testCase, norm(y), 0);
ref = py.importlib.import_module("radia._radia_pybind");
oracle = ref.HACApKPEECManager(py.numpy.asarray(centers), py.numpy.asarray(directions), ...
    py.numpy.asarray(lengths.'), py.numpy.asarray(widths.'), ...
    py.numpy.asarray(heights.'), py.numpy.asarray(sigmas.'));
verifyTrue(testCase, logical(oracle.BuildHMatrix(1e-10, int32(2), 3.0, int32(20), int32(0))));
verifyEqual(testCase, y, reshape(double(oracle.MatVec(py.numpy.asarray([1, -2, 0.5]))), [], 1));
delete(manager);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testHACApKChargeGramLifecycle(testCase)
% Guards: HAC Ap K Charge Gram Lifecycle.
centroids = [0, 0, 0; 1, 0, 0; 0, 1, 0];
measures = [0.5; 0.5; 0.5];
selfEnergy = [0.2; 0.2; 0.2];
before = radia.apiInfo();
manager = radia.HACApKChargeGram(centroids, measures, selfEnergy);
verifyTrue(testCase, manager.build(AcaEps=1e-10, LeafSize=2, Eta=2, ...
    MaxRank=20, PrintLevel=0));
created = radia.apiInfo();
verifyEqual(testCase, created.handle_count, before.handle_count + 1);
info = manager.info();
verifyTrue(testCase, info.valid);
verifyEqual(testCase, info.n_dof, 3);
verifyEqual(testCase, manager.entry(1, 1), selfEnergy(1), "AbsTol", 1e-14);
x = [1; -2; 0.5];
y = manager.matvec(x);
verifySize(testCase, y, [3, 1]);
verifyTrue(testCase, all(isfinite(y)));
ySym = manager.matvecSym(x);
yTranspose = manager.matvecTranspose(x);
verifySize(testCase, ySym, [3, 1]);
verifySize(testCase, yTranspose, [3, 1]);
verifyTrue(testCase, all(isfinite([ySym; yTranspose])));

manager.configureChargeMap(int32([0; 1; 2; 3]), int32([0; 1; 0]), [1; 1; 1], 2);
manager.configureGeometryMassMatrix(int32([0; 1]), int32([0; 1]), [1; 1], 2);
manager.configureMassMatrix(int32([0; 1]), int32([0; 1]), [2; 3], 2);
operatorInfo = manager.operatorInfo();
verifyTrue(testCase, operatorInfo.operator_configured);
activeStats = manager.configuredActiveHMatrixStats();
verifyEqual(testCase, activeStats.active_charges, activeStats.total_charges);
verifyEqual(testCase, activeStats.active_upper_leaves, ...
    activeStats.total_upper_leaves);
verifyEqual(testCase, manager.applyConfiguredGeometryMass([1; 2]), [1; 2], ...
    "AbsTol", 1e-14);
verifyEqual(testCase, manager.applyConfiguredMassRiesz([2; 3]), [2; 3], ...
    "AbsTol", 1e-14);
expectedDemag = manager.applyConfiguredDemag([1; 2]);
verifyTrue(testCase, all(isfinite(expectedDemag)));
invChi = 0.4;
expectedOperator = expectedDemag + invChi * [2; 6];
verifyEqual(testCase, ...
    manager.applyConfiguredLinearMaterialOperator(invChi, [1; 2]), ...
    expectedOperator, "AbsTol", 2e-12);
batchInput = [1, 2; -0.5, 0.25];
batchOutput = manager.applyConfiguredLinearMaterialOperatorMany( ...
    invChi, batchInput);
verifyEqual(testCase, batchOutput(1,:).', expectedOperator, "AbsTol", 2e-12);
verifyEqual(testCase, batchOutput(2,:).', ...
    manager.applyConfiguredLinearMaterialOperator(invChi, batchInput(2,:).'), ...
    "AbsTol", 2e-12);

basisOperator = [ ...
    manager.applyConfiguredLinearMaterialOperator(invChi, [1; 0]), ...
    manager.applyConfiguredLinearMaterialOperator(invChi, [0; 1])];
elementBlocks = manager.configuredLinearMaterialElementBlocks( ...
    invChi, int32([0; 1]), int32([0; 1; 2]));
verifyEqual(testCase, elementBlocks, diag(basisOperator), "AbsTol", 2e-12);
clusters = manager.configuredLinearMaterialCandidateClusters( ...
    int32([0; 1]), int32([0; 1; 2]), 2);
verifyClass(testCase, clusters.labels, "int32");
verifySize(testCase, clusters.labels, [2, 1]);
verifyGreaterThanOrEqual(testCase, clusters.labels, int32(0));
verifyLessThan(testCase, clusters.labels, int32(clusters.n_cluster));
verifyGreaterThanOrEqual(testCase, clusters.n_cluster, 1);
verifyLessThanOrEqual(testCase, clusters.n_cluster, 2);

manager.setConfiguredConstraints(int32(0));
verifyEqual(testCase, manager.operatorInfo().constraint_count, 1);
constrainedStats = manager.configuredActiveHMatrixStats();
verifyLessThan(testCase, constrainedStats.active_charges, ...
    constrainedStats.total_charges);
verifyLessThanOrEqual(testCase, constrainedStats.active_upper_leaves, ...
    constrainedStats.total_upper_leaves);
constrained = manager.applyConfiguredLinearMaterialOperator( ...
    invChi, [1; 2]);
verifyEqual(testCase, constrained(1), 0, "AbsTol", 1e-14);
verifyEqual(testCase, ...
    manager.applyConfiguredLinearMaterialOperatorMany(invChi, batchInput), ...
    [constrained.'; manager.applyConfiguredLinearMaterialOperator( ...
        invChi, batchInput(2,:).').'], "AbsTol", 2e-12);
manager.setConfiguredConstraints(int32.empty);

rhsBatch = [1, -0.25; 0.2, 0.75];
solvedBatch = manager.solveConfiguredLinearMaterialAutoPrecMany( ...
    invChi, rhsBatch, Tol=1e-11, MaxIt=5000);
verifySize(testCase, solvedBatch.m, size(rhsBatch));
verifySize(testCase, solvedBatch.iters, [size(rhsBatch,1), 1]);
for k = 1:size(rhsBatch,1)
    residual = manager.applyConfiguredLinearMaterialOperator( ...
        invChi, solvedBatch.m(k,:).') - rhsBatch(k,:).';
    verifyLessThan(testCase, norm(residual), 2e-9);
end

manager.setConfiguredConstraints(int32(0));
activeRhs = [0; 0.75];
activeState = manager.solveConfiguredLinearMaterialAutoPrecMany( ...
    invChi, activeRhs.', Tol=1e-11, MaxIt=5000).m.';
responseMatrix = [0, 1];
adjoints = manager.solveConfiguredLinearMaterialAutoPrecMany( ...
    invChi, responseMatrix, Tol=1e-11, MaxIt=5000).m;
reduced = manager.reduceConfiguredCandidateSchur( ...
    invChi, int32(0), activeRhs, activeState, responseMatrix, adjoints, ...
    Tol=1e-11, MaxIt=5000, SolveBatchSize=1, MassRiesz=false);
verifySize(testCase, reduced.schur, [1, 1]);
verifySize(testCase, reduced.rhs, [1, 1]);
verifySize(testCase, reduced.response, [1, 1]);
verifyTrue(testCase, all(isfinite([reduced.schur(:); reduced.rhs(:); ...
    reduced.response(:)])));
directional = manager.reduceConfiguredCandidateDirectionalSchur( ...
    invChi, int32(0), int32([0; 1]), 1, activeRhs, activeState, ...
    responseMatrix, adjoints, Tol=1e-11, MaxIt=5000, ...
    SolveBatchSize=1, MassRiesz=false);
verifyEqual(testCase, directional.schur, reduced.schur, "AbsTol", 2e-12);
verifyEqual(testCase, directional.rhs, reduced.rhs, "AbsTol", 2e-12);
verifyEqual(testCase, directional.response, reduced.response, ...
    "AbsTol", 2e-12);
verifyEqual(testCase, directional.coupling_rank, 1);
verifyError(testCase, @() manager.reduceConfiguredCandidateDirectionalSchur( ...
    invChi, 0.5, int32([0; 1]), 1, activeRhs, activeState, ...
    responseMatrix, adjoints), ...
    "radia:HACApKChargeGram:Int32Input");
verifyError(testCase, @() manager.reduceConfiguredCandidateDirectionalSchur( ...
    invChi, int32(0), double(intmax("int32")) + [0; 1], 1, ...
    activeRhs, activeState, responseMatrix, adjoints), ...
    "radia:HACApKChargeGram:Int32Input");
manager.setConfiguredConstraints(int32.empty);
demag = manager.demagMatrix();
nativeInput = demag.vector();
nativeInput.setValues([1; 2]);
nativeOutput = demag.matvec(nativeInput);
verifyEqual(testCase, nativeOutput.values(), expectedDemag, "AbsTol", 2e-13);
verifyTrue(testCase, isfield(manager.stats(), "n_dof"));
delete(manager);
retainedOutput = demag.matvec(nativeInput);
verifyEqual(testCase, retainedOutput.values(), expectedDemag, "AbsTol", 2e-13);
delete(retainedOutput); delete(nativeOutput); delete(nativeInput); delete(demag);

multi = radia.HACApKChargeGram(centroids, measures, selfEnergy);
multiCleanup = onCleanup(@() delete(multi));
verifyTrue(testCase, multi.build(AcaEps=1e-10, LeafSize=2, Eta=2, ...
    MaxRank=20, PrintLevel=0));
multi.configureChargeMap( ...
    int32([0; 1; 2; 3]), int32([0; 1; 2]), [1; 1; 1], 3);
multi.configureGeometryMassMatrix( ...
    int32([0; 1; 2]), int32([0; 1; 2]), [1; 1; 1], 3);
multi.configureMassMatrix( ...
    int32([0; 1; 2]), int32([0; 1; 2]), [2; 3; 4], 3);
multi.setConfiguredConstraints(int32([0; 1]));
multiRhs = [0; 0; 0.75];
multiState = multi.solveConfiguredLinearMaterialAutoPrecMany( ...
    invChi, multiRhs.', Tol=1e-11, MaxIt=5000).m.';
multiResponse = [0, 0, 1; 0, 0, -0.5];
multiAdjoints = multi.solveConfiguredLinearMaterialAutoPrecMany( ...
    invChi, multiResponse, Tol=1e-11, MaxIt=5000).m;
fullReduction = multi.reduceConfiguredCandidateSchur( ...
    invChi, int32([0; 1]), multiRhs, multiState, ...
    multiResponse, multiAdjoints, Tol=1e-11, MaxIt=5000, ...
    SolveBatchSize=1, MassRiesz=false);
direction = [2; -1];
unitDirection = direction / norm(direction);
directional = multi.reduceConfiguredCandidateDirectionalSchur( ...
    invChi, int32([0; 1]), int32([0; 2]), direction, ...
    multiRhs, multiState, multiResponse, multiAdjoints, ...
    Tol=1e-11, MaxIt=5000, SolveBatchSize=1, MassRiesz=false);
verifyEqual(testCase, directional.schur, ...
    unitDirection.' * fullReduction.schur * unitDirection, ...
    "AbsTol", 5e-11);
verifyEqual(testCase, directional.rhs, ...
    unitDirection.' * fullReduction.rhs, "AbsTol", 5e-11);
verifyEqual(testCase, directional.response, ...
    fullReduction.response * unitDirection, "AbsTol", 5e-11);
verifySize(testCase, directional.response, [2, 1]);
clear multiCleanup
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testHACApKSampledChargeGramFactories(testCase)
% Guards: HAC Ap K Sampled Charge Gram Factories.
points = [0, 0, 0; 1, 0, 0; 0, 2, 0];
weights = [0.5; 1.25; 2.0];
kernelEpsilon = 0.2;

laplace = radia.HACApKChargeGram.from_sampled_laplace( ...
    points, weights, kernelEpsilon, AcaEps=1e-12, LeafSize=4);
laplaceCleanup = onCleanup(@() delete(laplace));
expectedLaplace = zeros(3);
for i = 1:3
    for j = 1:3
        distance = sqrt(sum((points(i,:) - points(j,:)).^2) + kernelEpsilon^2);
        expectedLaplace(i,j) = weights(i) * weights(j) / (4 * pi * distance);
        verifyEqual(testCase, laplace.entry(i, j), expectedLaplace(i,j), ...
            "RelTol", 2e-14);
    end
end
x = [1; -0.5; 0.25];
verifyEqual(testCase, laplace.matvec(x), expectedLaplace * x, ...
    "AbsTol", 2e-12);

referenceLength = 3.5;
planar = radia.HACApKChargeGram.from_sampled_planar_log( ...
    points, weights, kernelEpsilon, referenceLength, Build=false);
planarCleanup = onCleanup(@() delete(planar));
verifyEqual(testCase, planar.NDOF, 3);
expectedPlanar = zeros(3);
for i = 1:3
    for j = 1:3
        distance = sqrt(sum((points(i,1:2) - points(j,1:2)).^2) + ...
            kernelEpsilon^2);
        expectedPlanar(i,j) = -weights(i) * weights(j) * ...
            log(distance / referenceLength) / (2 * pi);
        verifyEqual(testCase, planar.entry(i, j), expectedPlanar(i,j), ...
            "AbsTol", 2e-14);
    end
end
verifyTrue(testCase, planar.build(AcaEps=1e-12, LeafSize=4));
verifyEqual(testCase, planar.matvec(x), expectedPlanar * x, ...
    "AbsTol", 2e-12);
clear planarCleanup laplaceCleanup
end

function testHACApKLocalPolynomialFactory(testCase)
% Guards: HAC Ap K Local Polynomial Factory.
cellVerts = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
manager = radia.HACApKChargeGram.from_local_polynomials( ...
    cellVerts, 1, int32(0), 1, [0, 0, 0], ...
    [0.25, 0.25, 0.25], 1/6, AcaEps=1e-12, LeafSize=2);
cleanup = onCleanup(@() delete(manager));
verifyEqual(testCase, manager.NDOF, 1);
verifyGreaterThan(testCase, manager.entry(1, 1), 0);
verifyTrue(testCase, isfinite(manager.matvec(1)));
clear cleanup
end

function testHACApKHighOrderTetMatchesLocalPolynomial(testCase)
% Guards: HAC Ap K High Order Tet Matches Local Polynomial.
cellVerts = [0, 0, 0; 0.7, 0.1, 0; 0.1, 0.8, 0.05; 0.05, 0.2, 0.9];
exponents = int32([0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1]);
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a, b, b; b, a, b; b, b, a; b, b, b];
tetWeights = ones(4, 1) / 24;
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3, 1) / 6;

highOrder = radia.HACApKChargeGram.from_high_order_tet( ...
    cellVerts, zeros(0,3), 1, int32(zeros(4,1)), int32(zeros(4,1)), ...
    exponents, tetPoints, tetWeights, trianglePoints, triangleWeights, ...
    InnerTetPoints=tetPoints, InnerTetWeights=tetWeights, ...
    InnerTrianglePoints=trianglePoints, InnerTriangleWeights=triangleWeights, ...
    Build=false);
highOrderCleanup = onCleanup(@() delete(highOrder));
local = radia.HACApKChargeGram.from_local_polynomials( ...
    cellVerts, 1, int32(zeros(4,1)), eye(4), double(exponents), ...
    tetPoints, tetWeights, Build=false);
localCleanup = onCleanup(@() delete(local));
verifyEqual(testCase, highOrder.NDOF, 4);
highOrderGram = zeros(4);
localGram = zeros(4);
for i = 1:4
    for j = 1:4
        highOrderGram(i,j) = highOrder.entry(i, j);
        localGram(i,j) = local.entry(i, j);
    end
end
verifyEqual(testCase, highOrderGram, localGram, "RelTol", 3e-14, "AbsTol", 1e-18);
verifyEqual(testCase, highOrderGram, highOrderGram.', "RelTol", 2e-14);
verifyTrue(testCase, highOrder.build(AcaEps=1e-12, LeafSize=8));
x = [1; -0.5; 0.25; -0.125];
verifyEqual(testCase, highOrder.matvec(x), highOrderGram * x, "AbsTol", 2e-12);
clear localCleanup highOrderCleanup
end

function testHACApKCyclicImageRotations(testCase)
% Guards: HAC Ap K Cyclic Image Rotations.
cellVerts = [0, 0, 0; 0.7, 0.1, 0; 0.1, 0.8, 0.05; 0.05, 0.2, 0.9];
exponents = int32([0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1]);
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a, b, b; b, a, b; b, b, a; b, b, b];
tetWeights = ones(4, 1) / 24;
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3, 1) / 6;
manager = radia.HACApKChargeGram.from_high_order_tet( ...
    cellVerts, zeros(0,3), 1, int32(zeros(4,1)), int32(zeros(4,1)), ...
    exponents, tetPoints, tetWeights, trianglePoints, triangleWeights, ...
    InnerTetPoints=tetPoints, InnerTetWeights=tetWeights, ...
    InnerTrianglePoints=trianglePoints, InnerTriangleWeights=triangleWeights, ...
    ImageMasks=int32([0; 0; 0]), ImageSigns=ones(3,1), Build=false);
cleanup = onCleanup(@() delete(manager));
manager.setImageRotations([pi/2; pi; 3*pi/2]);
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=8));
verifyTrue(testCase, all(isfinite(manager.matvec(ones(4,1)))));
clear cleanup
end

function testHACApKCurvedHighOrderTetReferenceDensity(testCase)
% Guards: HAC Ap K Curved High Order Tet Reference Density.
vertices = [0, 0, 0; 2, 0, 0; 0, 3, 0; 0, 0, 4];
cellNodes = [vertices; ...
    (vertices(1,:) + vertices(2,:)) / 2; ...
    (vertices(2,:) + vertices(3,:)) / 2; ...
    (vertices(3,:) + vertices(1,:)) / 2; ...
    (vertices(1,:) + vertices(4,:)) / 2; ...
    (vertices(2,:) + vertices(4,:)) / 2; ...
    (vertices(3,:) + vertices(4,:)) / 2];
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a, b, b; b, a, b; b, b, a; b, b, b];
tetWeights = ones(4, 1) / 24;
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3, 1) / 6;
curvePoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
curveWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
common = {cellNodes, zeros(0,3), int32([0, 1, 2, 3]), int32(zeros(0,3)), ...
    1, int32(0), int32(0), int32([0, 0, 0]), tetPoints, tetWeights, ...
    trianglePoints, triangleWeights, curvePoints, curveWeights};
physical = radia.HACApKChargeGram.from_curved_high_order_tet( ...
    common{:}, ReferenceDensity=false, Build=false);
physicalCleanup = onCleanup(@() delete(physical));
reference = radia.HACApKChargeGram.from_curved_high_order_tet( ...
    common{:}, ReferenceDensity=true, Build=false);
referenceCleanup = onCleanup(@() delete(reference));
physicalEntry = physical.entry(1, 1);
referenceEntry = reference.entry(1, 1);
verifyGreaterThan(testCase, physicalEntry, 0);
verifyGreaterThan(testCase, referenceEntry, 0);
verifyEqual(testCase, physicalEntry / referenceEntry, 24^2, "RelTol", 3e-13);
verifyTrue(testCase, physical.build(AcaEps=1e-12, LeafSize=2));
verifyEqual(testCase, physical.matvec(1), physicalEntry, "RelTol", 2e-12);
clear referenceCleanup physicalCleanup
end

function testHACApKHexFarBlock(testCase)
% Guards: HAC Ap K Hex Far Block.
hexCellNodes = zeros(54, 3);
row = 1;
for offset = [0, 4]
    for iz = 0:2
        for iy = 0:2
            for ix = 0:2
                hexCellNodes(row,:) = [offset + ix/2, iy/2, iz/2];
                row = row + 1;
            end
        end
    end
end
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
manager = radia.HACApKChargeGram.from_hex( ...
    hexCellNodes, zeros(0,3), 2, 0, int32([0; 1]), int32([0; 0]), ...
    int32(zeros(2,3)), [0.25, 0.25, 0.25], 1/6, [1/3, 1/3], 1/2, ...
    gaussPoints, gaussWeights, gaussPoints, gaussWeights, ...
    [0.25, 0.25, 0.25], 1/6, [1/3, 1/3], 1/2, ...
    NearGrade=0.5, FarInnerFactor=1, Build=false);
cleanup = onCleanup(@() delete(manager));
verifyEqual(testCase, manager.NDOF, 2);
farEntry = manager.entry(1, 2);
verifyEqual(testCase, farEntry, manager.entry(2, 1), "RelTol", 2e-14);

[qx, qy, qz] = ndgrid(gaussPoints, gaussPoints, gaussPoints);
[wx, wy, wz] = ndgrid(gaussWeights, gaussWeights, gaussWeights);
points = [qx(:), qy(:), qz(:)];
weights = wx(:) .* wy(:) .* wz(:);
reference = 0;
source = points + [4, 0, 0];
for target = 1:size(points,1)
    distance = vecnorm(source - points(target,:), 2, 2);
    reference = reference + weights(target) * sum(weights ./ distance);
end
reference = reference / (4*pi);
verifyEqual(testCase, farEntry, reference, "RelTol", 3e-12);

gram = [manager.entry(1,1), farEntry; farEntry, manager.entry(2,2)];
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=4));
x = [1; -0.25];
verifyEqual(testCase, manager.matvecSym(x), gram*x, "AbsTol", 2e-11);
clear cleanup
end

function testHACApKHexSelfBlockDirectionalDerivative(testCase)
% Guards: HAC Ap K Hex Self Block Directional Derivative.
hexCellNodes = zeros(27, 3);
row = 1;
for iz = 0:2
    for iy = 0:2
        for ix = 0:2
            hexCellNodes(row,:) = [ix/2, iy/2, iz/2];
            row = row + 1;
        end
    end
end
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
factory = @(nodes) radia.HACApKChargeGram.from_hex( ...
    nodes, zeros(0,3), 1, 0, int32(zeros(4,1)), int32(zeros(4,1)), ...
    int32([0,0,0; 1,0,0; 0,1,0; 0,0,1]), ...
    [0.25,0.25,0.25], 1/6, [1/3,1/3], 1/2, ...
    gaussPoints, gaussWeights, gaussPoints, gaussWeights, ...
    [0.25,0.25,0.25], 1/6, [1/3,1/3], 1/2, Build=false);
manager = factory(hexCellNodes);
cleanup = onCleanup(@() delete(manager));
selfBlock = zeros(4);
for row = 1:4
    for col = 1:4
        selfBlock(row,col) = manager.entry(row,col);
    end
end
derivative = manager.hexVolumeSelfBlockDirectionalDerivative(1, hexCellNodes);
verifySize(testCase, derivative, [4,4]);
verifyEqual(testCase, derivative, -selfBlock, "RelTol", 3e-13, "AbsTol", 3e-14);
verifyEqual(testCase, derivative, derivative.', "AbsTol", 2e-14);

translation = repmat([0.25, -0.5, 0.75], 27, 1);
translationDerivative = manager.hexVolumeSelfBlockDirectionalDerivative( ...
    1, translation);
verifyEqual(testCase, translationDerivative, zeros(4), "AbsTol", 2e-13);

step = 1e-4;
plus = factory((1 + step) * hexCellNodes);
plusCleanup = onCleanup(@() delete(plus));
minus = factory((1 - step) * hexCellNodes);
minusCleanup = onCleanup(@() delete(minus));
plusBlock = zeros(4);
minusBlock = zeros(4);
for row = 1:4
    for col = 1:4
        plusBlock(row,col) = plus.entry(row,col);
        minusBlock(row,col) = minus.entry(row,col);
    end
end
finiteDifference = (plusBlock - minusBlock) / (2*step);
verifyLessThan(testCase, norm(derivative - finiteDifference, "fro") / ...
    norm(finiteDifference, "fro"), 2e-8);

affineVelocity = zeros(27, 3);
affineVelocity(:,1) = 0.15*hexCellNodes(:,1) + 0.07*hexCellNodes(:,2);
affineVelocity(:,2) = -0.04*hexCellNodes(:,1) + 0.11*hexCellNodes(:,2);
affineVelocity(:,3) = 0.05*hexCellNodes(:,1) - 0.09*hexCellNodes(:,3);
affineDerivative = manager.hexVolumeSelfBlockDirectionalDerivative( ...
    1, affineVelocity);
plusAffine = factory(hexCellNodes + step*affineVelocity);
plusAffineCleanup = onCleanup(@() delete(plusAffine));
minusAffine = factory(hexCellNodes - step*affineVelocity);
minusAffineCleanup = onCleanup(@() delete(minusAffine));
plusAffineBlock = zeros(4);
minusAffineBlock = zeros(4);
for row = 1:4
    for col = 1:4
        plusAffineBlock(row,col) = plusAffine.entry(row,col);
        minusAffineBlock(row,col) = minusAffine.entry(row,col);
    end
end
affineFiniteDifference = (plusAffineBlock - minusAffineBlock) / (2*step);
verifyLessThan(testCase, norm(affineDerivative - affineFiniteDifference, "fro") / ...
    norm(affineFiniteDifference, "fro"), 6e-6);
clear minusAffineCleanup plusAffineCleanup
clear minusCleanup plusCleanup cleanup
end

function testHACApKNonAffineHexSelfBlockDirectionalDerivative(testCase)
% Guards: HAC Ap K Non Affine Hex Self Block Directional Derivative.
hexCellNodes = zeros(27, 3);
row = 1;
for iz = 0:2
    for iy = 0:2
        for ix = 0:2
            hexCellNodes(row,:) = [ix/2, iy/2, iz/2];
            row = row + 1;
        end
    end
end
hexCellNodes(14,:) = hexCellNodes(14,:) + [0.03, -0.02, 0.04];
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
factory = @(nodes) radia.HACApKChargeGram.from_hex( ...
    nodes, zeros(0,3), 1, 0, int32(0), int32(0), int32([0,0,0]), ...
    [0.25,0.25,0.25], 1/6, [1/3,1/3], 1/2, ...
    gaussPoints, gaussWeights, gaussPoints, gaussWeights, ...
    [0.25,0.25,0.25], 1/6, [1/3,1/3], 1/2, Build=false);
manager = factory(hexCellNodes);
cleanup = onCleanup(@() delete(manager));
selfEntry = manager.entry(1,1);
derivative = manager.hexVolumeSelfBlockDirectionalDerivative(1, hexCellNodes);
verifyEqual(testCase, derivative, -selfEntry, "RelTol", 3e-11);

step = 1e-3;
plus = factory((1 + step) * hexCellNodes);
plusCleanup = onCleanup(@() delete(plus));
minus = factory((1 - step) * hexCellNodes);
minusCleanup = onCleanup(@() delete(minus));
finiteDifference = (plus.entry(1,1) - minus.entry(1,1)) / (2*step);
verifyEqual(testCase, derivative, finiteDifference, "RelTol", 2e-6);
% Exercise a genuinely non-affine velocity, not only Laplace homogeneity.
velocity = zeros(27,3);
velocity(14,:) = [0.02, -0.01, 0.03];
shapeDerivative = manager.hexVolumeSelfBlockDirectionalDerivative(1, velocity);
shapePlus = factory(hexCellNodes + step*velocity);
shapePlusCleanup = onCleanup(@() delete(shapePlus));
shapeMinus = factory(hexCellNodes - step*velocity);
shapeMinusCleanup = onCleanup(@() delete(shapeMinus));
shapeFD = (shapePlus.entry(1,1) - shapeMinus.entry(1,1))/(2*step);
verifyEqual(testCase, shapeDerivative, shapeFD, "RelTol", 2e-6, "AbsTol", 1e-12);
clear shapeMinusCleanup shapePlusCleanup
clear minusCleanup plusCleanup cleanup
end

function testHACApKHexFaceSelfBlockDirectionalDerivative(testCase)
% Guards: HAC Ap K Hex Face Self Block Directional Derivative.
hexCellNodes = zeros(27,3);
row = 1;
for ix = 0:2
    for iy = 0:2
        for iz = 0:2
            hexCellNodes(row,:) = [ix/2,iy/2,iz/2];
            row = row + 1;
        end
    end
end
quadFaceNodes = zeros(54,3);
row = 1;
for face = 1:6
    for iu = 0:2
        for iv = 0:2
            u = iu/2;
            v = iv/2;
            if face == 1
                point = [0,u,v];
            elseif face == 2
                point = [u,0,v];
            elseif face == 3
                point = [1,1-u,1-v];
            elseif face == 4
                point = [1-u,1,1-v];
            elseif face == 5
                point = [u,v,0];
            else
                point = [1-u,1-v,1];
            end
            quadFaceNodes(row,:) = point;
            row = row + 1;
        end
    end
end
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
volumeExponents = zeros(27,3);
row = 1;
for iz = 0:2
    for iy = 0:2
        for ix = 0:2
            volumeExponents(row,:) = [ix,iy,iz];
            row = row + 1;
        end
    end
end
oneFaceExponents = zeros(9,3);
row = 1;
for iy = 0:2
    for ix = 0:2
        oneFaceExponents(row,:) = [ix,iy,0];
        row = row + 1;
    end
end
faceExponents = repmat(oneFaceExponents,6,1);
manager = radia.HACApKChargeGram.from_hex( ...
    hexCellNodes, quadFaceNodes, 1, 6, ...
    int32([zeros(27,1);repelem((0:5).',9)]), ...
    int32([zeros(27,1);ones(54,1)]), ...
    int32([volumeExponents;faceExponents]), ...
    [0.25,0.25,0.25], 1/6, [1/3,1/3], 1/2, ...
    gaussPoints, gaussWeights, gaussPoints, gaussWeights, ...
    [0.25,0.25,0.25], 1/6, [1/3,1/3], 1/2, Build=false);
cleanup = onCleanup(@() delete(manager));
translation = repmat([0.25,-0.5,0.75],9,1);
derivative = manager.hexFaceSelfBlockDirectionalDerivative(5,translation);
verifySize(testCase, derivative, [9,9]);
verifyEqual(testCase, derivative, zeros(9), "AbsTol", 3e-12);
translation3 = reshape([0.25,-0.5,0.75],1,1,3);
    completeDerivative = manager.hexChargeGramDirectionalDerivative( ...
        repmat(translation3,1,27,1), repmat(translation3,6,9,1));
    verifySize(testCase, completeDerivative, [81,81]);
    verifyEqual(testCase, completeDerivative, zeros(81), "AbsTol", 2e-11);
    cellScaling = reshape(hexCellNodes,[1,27,3]);
    faceScaling = permute(reshape(quadFaceNodes,[9,6,3]),[2,1,3]);
    scalingDerivative = manager.hexChargeGramDirectionalDerivative( ...
        cellScaling,faceScaling);
    verifyTrue(testCase,manager.build( ...
        AcaEps=1e-10,LeafSize=8,Eta=1,MaxRank=81));
    cellBatch = cat(1,reshape(cellScaling,[1,1,27,3]), ...
        reshape(repmat(translation3,1,27,1),[1,1,27,3]));
    faceBatch = cat(1,reshape(faceScaling,[1,6,9,3]), ...
        reshape(repmat(translation3,6,9,1),[1,6,9,3]));
    left = linspace(-0.3,0.8,81).';
    right = linspace(0.7,-0.2,81).';
    contractions = manager.directionalDerivativeContractions( ...
        "hex",cellBatch,faceBatch,left,right);
    verifyEqual(testCase,contractions, ...
        [left.'*scalingDerivative*right;left.'*completeDerivative*right], ...
        "RelTol",2e-6,"AbsTol",2e-9);
    derivativeOperator = manager.directionalDerivativeOperator("hex", ...
    repmat(translation3,1,27,1), repmat(translation3,6,9,1), ...
    AcaEps=1e-12, LeafSize=128, Eta=2);
operatorCleanup = onCleanup(@() delete(derivativeOperator));
verifyEqual(testCase, derivativeOperator.NDOF, 81);
operatorInfo = derivativeOperator.info();
verifyTrue(testCase, operatorInfo.valid);
verifyTrue(testCase, isfinite(derivativeOperator.entry(1,1)));
delete(manager);
verifyEqual(testCase, derivativeOperator.matvecSym(ones(81,1)), ...
    completeDerivative*ones(81,1), "AbsTol", 2e-10);
clear operatorCleanup cleanup
end

function testHACApKWedgeFarBlock(testCase)
% Guards: HAC Ap K Wedge Far Block.
triangleNodes = [1, 0; 0, 1; 0, 0; 0.5, 0.5; 0, 0.5; 0.5, 0];
wedgeCellNodes = zeros(36, 3);
row = 1;
for offset = [0, 4]
    for z = [0, 0.5, 1]
        for node = 1:6
            wedgeCellNodes(row,:) = [offset + triangleNodes(node,1), ...
                triangleNodes(node,2), z];
            row = row + 1;
        end
    end
end
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3,1) / 6;
manager = radia.HACApKChargeGram.from_wedge( ...
    wedgeCellNodes, zeros(0,3), int32.empty, 2, 0, ...
    int32([0; 1]), int32([0; 0]), int32(zeros(2,3)), ...
    [0.25, 0.25, 0.25], 1/6, [1/3, 1/3], 1/2, ...
    trianglePoints, triangleWeights, gaussPoints, gaussWeights, ...
    gaussPoints, gaussWeights, [0.25, 0.25, 0.25], 1/6, ...
    [1/3, 1/3], 1/2, NearGrade=0.5, FarInnerFactor=1, Build=false);
cleanup = onCleanup(@() delete(manager));
verifyEqual(testCase, manager.NDOF, 2);
farEntry = manager.entry(1, 2);
verifyEqual(testCase, farEntry, manager.entry(2, 1), "RelTol", 2e-14);

points = [0.25, 0.5, 0.25; 0.5, 0.25, 0.5; 0.25, 0.25, 0.75];
weights = ones(3,1) / 6;
source = points + [4, 0, 0];
reference = 0;
for target = 1:size(points,1)
    distance = vecnorm(source - points(target,:), 2, 2);
    reference = reference + weights(target) * sum(weights ./ distance);
end
reference = reference / (4*pi);
verifyEqual(testCase, farEntry, reference, "RelTol", 3e-12);

gram = [manager.entry(1,1), farEntry; farEntry, manager.entry(2,2)];
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=4));
x = [1; -0.25];
verifyEqual(testCase, manager.matvecSym(x), gram*x, "AbsTol", 2e-11);
clear cleanup
end

function testHACApKTetAndWedgeSelfBlockDirectionalDerivatives(testCase)
% Guards: HAC Ap K Tet And Wedge Self Block Directional Derivatives.
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a,b,b; b,a,b; b,b,a; b,b,b];
tetWeights = ones(4,1)/24;
trianglePoints = [1/6,1/6; 2/3,1/6; 1/6,2/3];
triangleWeights = ones(3,1)/6;
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];

cellVerts = [0,0,0; 1,0,0; 0,1,0; 0,0,1];
faceVerts = cellVerts([1,3,2],:);
tet = radia.HACApKChargeGram.from_high_order_tet( ...
    cellVerts, faceVerts, 1, int32([0;0]), int32([0;1]), ...
    int32(zeros(2,3)), tetPoints, tetWeights, trianglePoints, ...
    triangleWeights, InnerTetPoints=tetPoints, ...
    InnerTetWeights=tetWeights, InnerTrianglePoints=trianglePoints, ...
    InnerTriangleWeights=triangleWeights, Build=false);
tetCleanup = onCleanup(@() delete(tet));
tetVolume = tet.tetVolumeSelfBlockDirectionalDerivative( ...
    1, repmat([0.25,-0.5,0.75],4,1));
tetFace = tet.tetFaceSelfBlockDirectionalDerivative( ...
    1, repmat([0.25,-0.5,0.75],3,1));
verifySize(testCase, tetVolume, [1,1]);
verifySize(testCase, tetFace, [1,1]);
verifyEqual(testCase, tetVolume, 0, "AbsTol", 2e-13);
verifyEqual(testCase, tetFace, 0, "AbsTol", 2e-13);
tetCellVelocity = reshape(repmat([0.25,-0.5,0.75],4,1),1,4,3);
tetFaceVelocity = reshape(repmat([0.25,-0.5,0.75],3,1),1,3,3);
tetComplete = tet.tetChargeGramDirectionalDerivative( ...
    tetCellVelocity,tetFaceVelocity);
tetRates = tet.tetChargeMapRowDirectionalRates( ...
    tetCellVelocity,tetFaceVelocity);
verifySize(testCase, tetComplete, [2,2]);
verifyEqual(testCase, tetComplete, zeros(2), "AbsTol", 3e-13);
verifyEqual(testCase, tetRates, zeros(2,1), "AbsTol", 3e-14);

triangleNodes = [1,0; 0,1; 0,0; 0.5,0.5; 0,0.5; 0.5,0];
wedgeCellNodes = zeros(18,3);
row = 1;
for z = [0,0.5,1]
    for node = 1:6
        wedgeCellNodes(row,:) = [triangleNodes(node,:),z];
        row = row + 1;
    end
end
wedgeFaceNodes = zeros(9,3);
wedgeFaceNodes(1:6,:) = [triangleNodes,zeros(6,1)];
wedge = radia.HACApKChargeGram.from_wedge( ...
    wedgeCellNodes, wedgeFaceNodes, int32(0), 1, 1, ...
    int32([0;0]), int32([0;1]), int32(zeros(2,3)), ...
    tetPoints, tetWeights, trianglePoints, triangleWeights, ...
    trianglePoints, triangleWeights, gaussPoints, gaussWeights, ...
    gaussPoints, gaussWeights, tetPoints, tetWeights, ...
    trianglePoints, triangleWeights, Build=false);
wedgeCleanup = onCleanup(@() delete(wedge));
wedgeVolume = wedge.wedgeVolumeSelfBlockDirectionalDerivative( ...
    1, repmat([0.25,-0.5,0.75],18,1));
wedgeFace = wedge.wedgeFaceSelfBlockDirectionalDerivative( ...
    1, repmat([0.25,-0.5,0.75],6,1));
verifySize(testCase, wedgeVolume, [1,1]);
verifySize(testCase, wedgeFace, [1,1]);
verifyEqual(testCase, wedgeVolume, 0, "AbsTol", 3e-12);
verifyEqual(testCase, wedgeFace, 0, "AbsTol", 3e-12);
wedgeCellVelocity = reshape(repmat([0.25,-0.5,0.75],18,1),1,18,3);
wedgeFaceVelocity = reshape(repmat([0.25,-0.5,0.75],9,1),1,9,3);
wedgeComplete = wedge.wedgeChargeGramDirectionalDerivative( ...
    wedgeCellVelocity,wedgeFaceVelocity);
verifySize(testCase, wedgeComplete, [2,2]);
verifyEqual(testCase, wedgeComplete, zeros(2), "AbsTol", 4e-12);
clear wedgeCleanup tetCleanup
end

function testHACApKConfiguredFieldRowsAndBatchedDerivatives(testCase)
% Guards: HAC Ap K Configured Field Rows And Batched Derivatives.
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a,b,b; b,a,b; b,b,a; b,b,b];
tetWeights = ones(4,1)/24;
trianglePoints = [1/6,1/6; 2/3,1/6; 1/6,2/3];
triangleWeights = ones(3,1)/6;
cellVerts = [0,0,0; 1,0,0; 0,1,0; 0,0,1];
faceVerts = cellVerts([1,3,2],:);
manager = radia.HACApKChargeGram.from_high_order_tet( ...
    cellVerts, faceVerts, 1, int32([0;0]), int32([0;1]), ...
    int32(zeros(2,3)), tetPoints, tetWeights, trianglePoints, ...
    triangleWeights, InnerTetPoints=tetPoints, ...
    InnerTetWeights=tetWeights, InnerTrianglePoints=trianglePoints, ...
    InnerTriangleWeights=triangleWeights, Build=false);
cleanup = onCleanup(@() delete(manager));
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=4));
manager.configureChargeMap(int32([0;1;2]), int32([0;1]), [1;1], 2);

observations = [2,2,2; -0.5,0.25,0.3];
weights = zeros(2,2,3);
weights(1,:,1) = [1,-0.5];
weights(2,:,2) = [0.25,1.5];
rows = manager.configuredFieldFunctionalRows(observations, weights);
verifySize(testCase, rows, [2,2]);
verifyTrue(testCase, all(isfinite(rows), "all"));

cellVelocity = zeros(1,1,4,3);
faceVelocity = zeros(1,1,3,3);
derivative = manager.configuredFieldFunctionalRowsDirectionalDerivative( ...
    observations, weights, cellVelocity, faceVelocity);
verifySize(testCase, derivative, [1,2,2]);
verifyEqual(testCase, derivative, zeros(1,2,2), "AbsTol", 1e-14);

left = [1,-0.25; 0.5,2];
right = [0.75;-1];
contractions = manager.directionalDerivativeContractionsMany( ...
    "tet", cellVelocity, faceVelocity, left, right);
verifySize(testCase, contractions, [2,1]);
verifyEqual(testCase, contractions, zeros(2,1), "AbsTol", 1e-14);
clear cleanup
end

function testHACApKPlanar2DCellEdgeFarBlock(testCase)
% Guards: HAC Ap K Planar2 D Cell Edge Far Block.
cellMap = [0, 0; 1, 0; 0, 1; 0, 0];
edgeMap = [4, 0; 0, 1];
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3,1) / 6;
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
manager = radia.HACApKChargeGram.from_planar_2d( ...
    2, 1, cellMap, int32(0), edgeMap, 1, 1, int32([0; 0]), ...
    int32([0; 1]), int32(zeros(2,3)), trianglePoints, triangleWeights, ...
    gaussPoints, gaussWeights, gaussPoints, gaussWeights, ...
    gaussPoints, gaussWeights, trianglePoints, triangleWeights, ...
    NearGrade=0.5, FarInnerFactor=1, Build=false);
cleanup = onCleanup(@() delete(manager));
verifyEqual(testCase, manager.NDOF, 2);
farEntry = manager.entry(1, 2);
verifyEqual(testCase, farEntry, manager.entry(2, 1), "RelTol", 2e-14);

referenceTrianglePoints = [2/3, 1/6; 1/6, 2/3; 1/6, 1/6];
edgePoints = [4 * ones(size(gaussPoints)), gaussPoints];
reference = 0;
for target = 1:size(referenceTrianglePoints,1)
    distance = vecnorm(edgePoints - referenceTrianglePoints(target,:), 2, 2);
    reference = reference - triangleWeights(target) * ...
        sum(gaussWeights .* log(distance));
end
reference = reference / (2*pi);
verifyEqual(testCase, farEntry, reference, "RelTol", 3e-12);

gram = [manager.entry(1,1), farEntry; farEntry, manager.entry(2,2)];
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=4));
x = [0.75; -0.4];
verifyEqual(testCase, manager.matvecSym(x), gram*x, "AbsTol", 2e-11);
clear cleanup
end

function testHACApKCurvedPolytopeMatchesCurvedTet(testCase)
% Guards: HAC Ap K Curved Polytope Matches Curved Tet.
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
cellVerticesGeometry = cat(3, vertices, ...
    [0, 0, 0; 1, 0, 0; 0, -1, 0; 0, 0, -1]);
cellNodes = zeros(20, 3);
for cell = 1:2
    v = cellVerticesGeometry(:,:,cell);
    rows = 10*(cell-1) + (1:10);
    cellNodes(rows,:) = [v; ...
        (v(1,:) + v(2,:))/2; (v(2,:) + v(3,:))/2; ...
        (v(3,:) + v(1,:))/2; (v(1,:) + v(4,:))/2; ...
        (v(2,:) + v(4,:))/2; (v(3,:) + v(4,:))/2];
end
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a, b, b; b, a, b; b, b, a; b, b, b];
tetWeights = ones(4, 1) / 24;
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3, 1) / 6;
curvePoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
curveWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];

polytope = radia.HACApKChargeGram.from_curved_polytope( ...
    cellNodes, int32([0; 1; 2]), [0.25, 0.25, 0.25; 0.25, -0.25, -0.25], ...
    [1/6; 1/6], zeros(0,3), int32(0), zeros(0,3), zeros(0,1), ...
    tetPoints, tetWeights, trianglePoints, triangleWeights, ...
    curvePoints, curveWeights, 2, Build=false);
polytopeCleanup = onCleanup(@() delete(polytope));
highOrder = radia.HACApKChargeGram.from_curved_high_order_tet( ...
    cellNodes, zeros(0,3), int32([0,1,2,3; 0,1,4,5]), ...
    int32(zeros(0,3)), 2, int32([0;1]), int32([0;0]), ...
    int32(zeros(2,3)), tetPoints, tetWeights, trianglePoints, ...
    triangleWeights, curvePoints, curveWeights, Build=false);
highOrderCleanup = onCleanup(@() delete(highOrder));
verifyEqual(testCase, polytope.NDOF, 2);
polytopeGram = zeros(2);
highOrderGram = zeros(2);
for i = 1:2
    for j = 1:2
        polytopeGram(i,j) = polytope.entry(i,j);
        highOrderGram(i,j) = highOrder.entry(i,j);
    end
end
verifyEqual(testCase, polytopeGram, highOrderGram, "RelTol", 3e-13, ...
    "AbsTol", 2e-15);
verifyTrue(testCase, polytope.build(AcaEps=1e-12, LeafSize=4));
x = [1; -0.3];
verifyEqual(testCase, polytope.matvecSym(x), polytopeGram*x, "AbsTol", 2e-11);
clear highOrderCleanup polytopeCleanup
end

function testHACApKAnalyticTetFactory(testCase)
% Guards: HAC Ap K Analytic Tet Factory.
cellVerts = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
faceVerts = [ ...
    0, 0, 0; 0, 1, 0; 1, 0, 0; ...
    0, 0, 0; 1, 0, 0; 0, 0, 1; ...
    0, 0, 0; 0, 0, 1; 0, 1, 0; ...
    1, 0, 0; 0, 1, 0; 0, 0, 1];
manager = radia.HACApKChargeGram.from_analytic_tet( ...
    cellVerts, faceVerts, 1, Build=false);
cleanup = onCleanup(@() delete(manager));
verifyEqual(testCase, manager.NDOF, 5);
gram = zeros(5);
for i = 1:5
    for j = 1:5
        gram(i,j) = manager.entry(i, j);
    end
end
verifyTrue(testCase, all(isfinite(gram), "all"));
verifyGreaterThan(testCase, min(diag(gram)), 0);
verifyEqual(testCase, gram, gram.', "RelTol", 2e-12);
verifyTrue(testCase, manager.build(AcaEps=1e-10, LeafSize=8));
x = [1; -0.5; 0.25; -0.125; 0.0625];
verifyEqual(testCase, manager.matvec(x), gram * x, "AbsTol", 2e-10);
clear cleanup
end

function testHACApKAnalyticPolytopeMatchesTet(testCase)
% Guards: HAC Ap K Analytic Polytope Matches Tet.
cellVerts = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
faceVerts = [ ...
    0, 0, 0; 0, 1, 0; 1, 0, 0; ...
    0, 0, 0; 1, 0, 0; 0, 0, 1; ...
    0, 0, 0; 0, 0, 1; 0, 1, 0; ...
    1, 0, 0; 0, 1, 0; 0, 0, 1];
faceCentroids = zeros(4, 3);
faceMeasures = zeros(4, 1);
for face = 1:4
    triangle = faceVerts((3*face-2):(3*face), :);
    faceCentroids(face,:) = mean(triangle, 1);
    faceMeasures(face) = norm(cross( ...
        triangle(2,:) - triangle(1,:), triangle(3,:) - triangle(1,:))) / 2;
end
tet = radia.HACApKChargeGram.from_analytic_tet( ...
    cellVerts, faceVerts, 1, Build=false);
tetCleanup = onCleanup(@() delete(tet));
polytope = radia.HACApKChargeGram.from_analytic_polytope( ...
    faceVerts, int32([0; 4]), [0.25, 0.25, 0.25], 1/6, ...
    faceVerts, int32((0:4).'), faceCentroids, faceMeasures, 1, Build=false);
polytopeCleanup = onCleanup(@() delete(polytope));
tetGram = zeros(5);
polytopeGram = zeros(5);
for i = 1:5
    for j = 1:5
        tetGram(i,j) = tet.entry(i, j);
        polytopeGram(i,j) = polytope.entry(i, j);
    end
end
verifyEqual(testCase, polytopeGram(2:end,2:end), tetGram(2:end,2:end), ...
    "RelTol", 5e-12, "AbsTol", 5e-14);
relativeDifference = abs(polytopeGram - tetGram) ./ max(abs(tetGram), 1e-14);
verifyLessThan(testCase, max(relativeDifference, [], "all"), 5e-4);
verifyTrue(testCase, polytope.build(AcaEps=1e-10, LeafSize=8));
x = [1; -0.5; 0.25; -0.125; 0.0625];
verifyEqual(testCase, polytope.matvec(x), polytopeGram * x, "AbsTol", 2e-10);
clear polytopeCleanup tetCleanup
end

function testHACApKGeometryMassWithoutChargeMap(testCase)
% Guards: HAC Ap K Geometry Mass Without Charge Map.
manager = radia.HACApKChargeGram( ...
    [0, 0, 0; 1, 0, 0; 0, 1, 0], [1; 1; 1], [0; 0; 0]);
cleanup = onCleanup(@() delete(manager));
manager.configureGeometryMassMatrix( ...
    int32([0; 1; 2]), int32([0; 1; 2]), [2; 3; 4], 3);
verifyEqual(testCase, manager.applyConfiguredGeometryMass([1; 2; 3]), ...
    [2; 6; 12], "AbsTol", 1e-14);
verifyEqual(testCase, manager.operatorInfo().constraint_count, 0);
clear cleanup
end
