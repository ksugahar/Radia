function tests = test_radia_mex_hdiv
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, true);
end

function testPersistentHDivFieldEvaluators(testCase)
% Guards: persistent cloud evaluator and same-kernel direct application.
cloud = radia.HDivFieldEvaluator.fromCloud([0, 0, 0; 1, 0, 0], [1; -0.25]);
cleanup = onCleanup(@() delete(cloud));
field = cloud.field([0, 1, 0; 0, 0, 2], Algorithm="direct");
ref = py.importlib.import_module("radia._radia_pybind");
factory = py.getattr(ref, "_HDivFieldEvaluator");
oracle = factory.from_cloud(py.numpy.asarray([0, 0, 0; 1, 0, 0]), ...
    py.numpy.asarray([1, -0.25]));
verifyEqual(testCase, field, double(oracle.field(py.numpy.asarray([0, 1, 0; 0, 0, 2]), "direct")));
verifySize(testCase, field, [2, 3]);
verifyTrue(testCase, all(isfinite(field), "all"));
stats = cloud.stats();
verifyEqual(testCase, stats.source_count, 2);
verifyEqual(testCase, cloud.candidateAlgorithm(2), "direct");
verifyEqual(testCase, cloud.lastAlgorithm(), "direct");
gradientPoint = [1, 2, 3];
single = radia.HDivFieldEvaluator.fromCloud([0, 0, 0], 2);
singleCleanup = onCleanup(@() delete(single));
gradient = single.fieldGradient(gradientPoint);
displacement = gradientPoint(:);
radius = norm(displacement);
expectedGradient = 2 * (eye(3) / radius^3 - ...
    3 * (displacement * displacement.') / radius^5);
verifySize(testCase, gradient, [1, 3, 3]);
verifyEqual(testCase, squeeze(gradient(1,:,:)), expectedGradient, ...
    "AbsTol", 5e-15);
volumePoints = [0.15,0.20,0.10; 0.25,0.10,0.15];
fieldCoefficient = cloud.coefficientFunction(Algorithm="direct");
coefficientCleanup = onCleanup(@() delete(fieldCoefficient));
fieldCoefficientInfo = fieldCoefficient.info();
verifyEqual(testCase, string(fieldCoefficientInfo.kind), "hdiv_field");
verifyEqual(testCase, string(fieldCoefficientInfo.algorithm), "direct");
verifyEqual(testCase, ...
    fieldCoefficient.evaluate(testCase.TestData.meshPath, volumePoints), ...
    cloud.field(volumePoints, Algorithm="direct")/(4*pi), ...
    "RelTol", 3e-13, "AbsTol", 3e-15);

planar = radia.PlanarFieldEvaluator.create([0, 0; 1, 0], [1; -0.5]);
planarCleanup = onCleanup(@() delete(planar));
planarField = planar.field([0.25, 0.5; 2, 0.2]);
verifySize(testCase, planarField, [2, 2]);
verifySize(testCase, planar.az([0.25, 0.5; 2, 0.2]), [2, 1]);
verifyTrue(testCase, all(isfinite(planarField), "all"));
verifyEqual(testCase, planar.stats().base_source_count, 2);
planarCoefficient = planar.coefficientFunction();
planarCoefficientCleanup = onCleanup(@() delete(planarCoefficient));
planarCoefficientInfo = planarCoefficient.info();
verifyEqual(testCase, string(planarCoefficientInfo.kind), "planar_hdiv_field");
verifyEqual(testCase, planarCoefficientInfo.source_angle, 0);
verifyEqual(testCase, planarCoefficientInfo.target_angle, 0);
verifyEqual(testCase, ...
    planarCoefficient.evaluate(testCase.TestData.meshPath, volumePoints), ...
    planar.field(volumePoints(:,1:2)), "RelTol", 3e-14, "AbsTol", 2e-15);
clear planarCoefficientCleanup planarCleanup coefficientCleanup ...
    singleCleanup cleanup
end

function testChargeGramConfiguredFieldEvaluator(testCase)
% Guards: Charge Gram Configured Field Evaluator.
cellVerts = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
a = 0.5854101966249685;
b = 0.1381966011250105;
tetPoints = [a, b, b; b, a, b; b, b, a; b, b, b];
tetWeights = ones(4, 1) / 24;
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3, 1) / 6;
manager = radia.HACApKChargeGram.from_high_order_tet( ...
    cellVerts, zeros(0,3), 1, int32(0), int32(0), int32([0,0,0]), ...
    tetPoints, tetWeights, trianglePoints, triangleWeights, Build=false);
managerCleanup = onCleanup(@() delete(manager));
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=2));
manager.configureChargeMap(int32([0;1]), int32(0), 1, 1);
configured = manager.createFieldEvaluator(1);
configuredCleanup = onCleanup(@() delete(configured));

volume = [reshape(cellVerts.', 1, []), 1, 0, 0, 0];
reference = radia.HDivFieldEvaluator.fromTet(volume, zeros(0,22));
referenceCleanup = onCleanup(@() delete(reference));
observations = [2, 2, 2; -0.5, 0.25, 0.3; 0.3, 0.2, 1.5];
ref = py.importlib.import_module("radia._radia_pybind");
pyVolume = py.numpy.asarray(volume).reshape(int32(1), int32(16));
pySurface = py.numpy.zeros(py.tuple({int32(0), int32(22)}));
factory = py.getattr(ref, "_HDivFieldEvaluator");
oracle = factory.from_tet(pyVolume, pySurface);
verifyEqual(testCase, reference.field(observations, Algorithm="direct"), ...
    double(oracle.field(py.numpy.asarray(observations), "direct")));
verifyEqual(testCase, configured.field(observations, Algorithm="direct"), ...
    reference.field(observations, Algorithm="direct"), ...
    "RelTol", 3e-13, "AbsTol", 2e-15);

magnetization = 0.7;
magnetizationJacobian = [0.25; -0.4];
cellVelocity = zeros(2,1,4,3);
translation = [0.02, -0.01, 0.03];
cellVelocity(2,1,:,:) = reshape(repmat(translation, 4, 1), 1, 1, 4, 3);
faceVelocity = zeros(2,0,3,3);
shapeDerivative = manager.configuredFieldValuesShapeDerivative( ...
    observations, magnetization, magnetizationJacobian, ...
    cellVelocity, faceVelocity);
verifySize(testCase, shapeDerivative, [2, size(observations,1), 3]);
stateUnit = manager.createFieldEvaluator(1);
stateUnitCleanup = onCleanup(@() delete(stateUnit));
stateField = stateUnit.field(observations, Algorithm="direct") / (4*pi);
stateGradient = configured.fieldGradient(observations) / (4*pi);
expectedFirst = magnetizationJacobian(1) * stateField;
expectedSecond = magnetizationJacobian(2) * stateField;
for observation = 1:size(observations,1)
    expectedSecond(observation,:) = expectedSecond(observation,:) - ...
        magnetization * ...
        (squeeze(stateGradient(observation,:,:)) * translation.').';
end
verifyEqual(testCase, squeeze(shapeDerivative(1,:,:)), expectedFirst, ...
    "RelTol", 5e-12, "AbsTol", 3e-14);
verifyEqual(testCase, squeeze(shapeDerivative(2,:,:)), expectedSecond, ...
    "RelTol", 5e-12, "AbsTol", 3e-14);
clear stateUnitCleanup referenceCleanup configuredCleanup managerCleanup
end

function testChargeGramConfiguredPlanarFieldEvaluator(testCase)
% Guards: Charge Gram Configured Planar Field Evaluator.
cellMap = [0, 0; 1, 0; 0, 1; 0, 0];
edgeMap = [4, 0; 0, 1];
trianglePoints = [1/6, 1/6; 2/3, 1/6; 1/6, 2/3];
triangleWeights = ones(3,1) / 6;
gaussPoints = 0.5 * ([-0.906179845938664; -0.538469310105683; 0; ...
    0.538469310105683; 0.906179845938664] + 1);
gaussWeights = 0.5 * [0.236926885056189; 0.478628670499367; ...
    0.568888888888889; 0.478628670499367; 0.236926885056189];
manager = radia.HACApKChargeGram.from_planar_2d( ...
    2, 1, cellMap, int32(0), edgeMap, 1, 1, int32([0;0]), ...
    int32([0;1]), int32(zeros(2,3)), trianglePoints, triangleWeights, ...
    gaussPoints, gaussWeights, gaussPoints, gaussWeights, ...
    gaussPoints, gaussWeights, trianglePoints, triangleWeights, Build=false);
managerCleanup = onCleanup(@() delete(manager));
verifyTrue(testCase, manager.build(AcaEps=1e-12, LeafSize=4));
manager.configureChargeMap(int32([0;1;2]), int32([0;1]), [1;1], 2);
configured = manager.createPlanarFieldEvaluator([1; -0.5]);
configuredCleanup = onCleanup(@() delete(configured));

vertices = [1, 0; 0, 1; 0, 0];
mid01 = (vertices(1,:) + vertices(2,:)) / 2;
mid12 = (vertices(2,:) + vertices(3,:)) / 2;
mid20 = (vertices(3,:) + vertices(1,:)) / 2;
subtriangles = cat(3, [vertices(1,:); mid01; mid20], ...
    [mid01; vertices(2,:); mid12], [mid20; mid12; vertices(3,:)], ...
    [mid01; mid12; mid20]);
cellPoints = zeros(12,2);
cellWeights = zeros(12,1);
row = 1;
for subtriangle = 1:4
    tri = subtriangles(:,:,subtriangle);
    edge1 = tri(2,:) - tri(1,:);
    edge2 = tri(3,:) - tri(1,:);
    scale = abs(det([edge1; edge2]));
    for q = 1:3
        cellPoints(row,:) = tri(1,:) + trianglePoints(q,1)*edge1 + ...
            trianglePoints(q,2)*edge2;
        cellWeights(row) = scale * triangleWeights(q);
        row = row + 1;
    end
end
edgePoints = [4*ones(size(gaussPoints)), gaussPoints];
reference = radia.PlanarFieldEvaluator.create( ...
    [cellPoints; edgePoints], [cellWeights; -0.5*gaussWeights]);
referenceCleanup = onCleanup(@() delete(reference));
observations = [2, 1.5; -0.5, 0.25; 5, 2];
verifyEqual(testCase, configured.field(observations), reference.field(observations), ...
    "RelTol", 3e-14, "AbsTol", 2e-15);
verifyEqual(testCase, configured.az(observations), reference.az(observations), ...
    "RelTol", 3e-14, "AbsTol", 2e-15);
clear referenceCleanup configuredCleanup managerCleanup
end

function testAffineCellSelfEnergyShapeDerivative(testCase)
% Guards: array layout and the same affine derivative kernel in both bindings.
nodes = [0,0,0; 1,0,0; 0,1,0; 0,0,1];
velocities = zeros(2,4,3);
velocities(1,:,1) = nodes(:,1).';
velocities(1,:,2) = nodes(:,2).';
velocities(1,:,3) = nodes(:,3).';
velocities(2,:,1) = 0.25;
velocities(2,:,2) = -0.5;
velocities(2,:,3) = 0.75;
result = radia.topopt.affineCellSelfEnergyShapeDerivative( ...
    "tet", nodes, velocities);
verifyGreaterThan(testCase, result.value, 0);
verifySize(testCase, result.derivative, [2,1]);
verifyTrue(testCase, all(isfinite(result.derivative)));
verifyEqual(testCase, result.derivative(2), 0, "AbsTol", 2e-13);
ref = py.importlib.import_module("radia._radia_pybind");
differentiate = py.getattr(ref, "_AffineCellSelfEnergyShapeDerivative");
expected = differentiate("tet", py.numpy.asarray(nodes), ...
    py.numpy.asarray(velocities));
verifyEqual(testCase, result.value, double(expected{"value"}));
verifyEqual(testCase, result.derivative, reshape(double(expected{"derivative"}), [], 1));
end
