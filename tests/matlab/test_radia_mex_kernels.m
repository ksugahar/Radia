function tests = test_radia_mex_kernels
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, false);
end

function testComplexMixedGalerkinKernels(testCase)
% Guards: Complex Mixed Galerkin Kernels.
Kkk = [4 + 1i, 0.3 - 0.2i; 0.3 + 0.2i, 3 - 0.5i];
Kke = [0.2 + 0.1i; 0.4 - 0.3i];
Kek = [0.5 - 0.2i, 0.1 + 0.4i];
Kee = 2.5 + 0.7i;
actual = radia.schurComplement(Kkk, Kke, Kek, Kee);
expected = Kkk - Kke * (Kee \ Kek);
verifyEqual(testCase, actual, expected, "AbsTol", 1e-14);

A = [3 + 1i, 0.2; -0.1i, 2 - 0.4i];
b = [1 + 0.5i; -0.2 + 1i];
verifyEqual(testCase, radia.denseSolve(A, b), A \ b, "AbsTol", 1e-14);
end

function testEVRSTMethodAlgebra(testCase)
% Guards: EVRST Method Algebra.
C = [1, 0; 0, 1; 1, -1];
D = zeros(1, 3);
G = zeros(2, 1);
Q = [1; 0];
MR = [4, 0.2, 0.1; 0.2, 3, 0.4; 0.1, 0.4, 2];
ML = [2, 0.1, 0; 0.1, 5, 0.3; 0, 0.3, 4];
P = [1; 2; -1];

result = radia.evrsTMethod(C, D, G, Q, MR, ML, P);
CQ = C * Q;
ref = py.importlib.import_module("radia._radia_pybind");
assemble = py.getattr(ref, "_EVRSTMethodAlgebra");
expected = assemble(py.numpy.asarray(C), py.numpy.asarray(D).reshape(int32(1), int32(3)), ...
    py.numpy.asarray(G).reshape(int32(2), int32(1)), ...
    py.numpy.asarray(Q).reshape(int32(2), int32(1)), ...
    py.numpy.asarray(MR), py.numpy.asarray(ML), ...
    py.numpy.asarray(P).reshape(int32(3), int32(1)));
for name = ["current_evrs", "resistance_t", "inductance_t", "resistance_evrs", ...
        "inductance_evrs", "port_t", "port_evrs"]
    verifyEqual(testCase, result.(name), double(expected{name}));
end
verifyEqual(testCase, result.current_evrs, CQ, "AbsTol", 1e-14);
verifyEqual(testCase, result.resistance_t, C' * MR * C, "AbsTol", 1e-14);
verifyEqual(testCase, result.inductance_t, C' * ML * C, "AbsTol", 1e-14);
verifyEqual(testCase, result.resistance_evrs, CQ' * MR * CQ, "AbsTol", 1e-14);
verifyEqual(testCase, result.port_evrs, Q' * C' * P, "AbsTol", 1e-14);
verifyEqual(testCase, result.diagnostics.div_curl_norm, 0, "AbsTol", 1e-14);
verifyEqual(testCase, result.diagnostics.evrs_resistance_galerkin_residual, ...
    0, "AbsTol", 1e-14);
end

function testSIBCKernels(testCase)
% Guards: SIBC Kernels.
s = 1i * 2 * pi * 750;
sigma = 5.8e7;
mu = 4 * pi * 1e-7;
surfaceMeasure = 0.03;
kSibc = 2.4;
d = 0.2;
verifyEqual(testCase, radia.skinImpedance(s, sigma, mu), ...
    sqrt(mu * s / sigma), "AbsTol", 1e-18);
verifyEqual(testCase, radia.sibcAdmittanceTail(s, surfaceMeasure, sigma, mu), ...
    surfaceMeasure * sqrt(sigma / (mu * s)), "RelTol", 1e-14);
z = (s + d) / (kSibc * sqrt(s));
verifyEqual(testCase, radia.sibcTerminationImpedance(s, kSibc, d), ...
    z, "RelTol", 1e-14);
verifyEqual(testCase, radia.sibcTerminationAdmittance(s, kSibc, d), ...
    1 / z, "RelTol", 1e-14);
ref = py.importlib.import_module("radia._radia_pybind");
skin = py.getattr(ref, "_SkinImpedance");
tail = py.getattr(ref, "_SIBCAdmittanceTail");
impedance = py.getattr(ref, "_SIBCSchurTerminationImpedance");
admittance = py.getattr(ref, "_SIBCSchurTerminationAdmittance");
pyS = py.complex(real(s), imag(s));
verifyEqual(testCase, radia.skinImpedance(s, sigma, mu), pythonComplex(skin(pyS, sigma, mu)));
verifyEqual(testCase, radia.sibcAdmittanceTail(s, surfaceMeasure, sigma, mu), ...
    pythonComplex(tail(pyS, surfaceMeasure, sigma, mu)));
verifyEqual(testCase, radia.sibcTerminationImpedance(s, kSibc, d), ...
    pythonComplex(impedance(pyS, kSibc, d)));
verifyEqual(testCase, radia.sibcTerminationAdmittance(s, kSibc, d), ...
    pythonComplex(admittance(pyS, kSibc, d)));
end

function value = pythonComplex(z)
value = complex(double(z.real), double(z.imag));
end

function testHybridVIMDenseParity(testCase)
% Guards: matrix layout and multiple right-hand sides across bindings.
A = [6, 1; 2, 4];
b = [1, 2; 4, 3];
keepEliminate = [2, 3; 4, 1];
eliminateKeep = [1, 4; 2, 5];
ref = py.importlib.import_module("radia._radia_pybind");
solve = py.getattr(ref, "_HybridVIMSolve");
schur = py.getattr(ref, "_HybridVIMSchurComplement");
expectedSolve = solve(py.numpy.asarray(A), py.numpy.asarray(b));
expectedSchur = schur(py.numpy.asarray(b), py.numpy.asarray(keepEliminate), ...
    py.numpy.asarray(eliminateKeep), py.numpy.asarray(A));
verifyEqual(testCase, radia.internal.callMex("hybrid_vim.solve", A, b), ...
    double(expectedSolve.real));
verifyEqual(testCase, radia.internal.callMex("hybrid_vim.schur", b, keepEliminate, eliminateKeep, A), ...
    double(expectedSchur.real));
end

function testComplexBiotSavartKernels(testCase)
% Guards: Complex Biot Savart Kernels.
segments = zeros(1, 2, 3);
segments(1, 2, 3) = 1;
obs = [0.3, 0.4, 0.5; -0.2, 0.1, 0.7];
currentRe = 1;
currentIm = 2;

[hRe, hIm] = radia.hFromSegmentsComplex(segments, obs, currentRe, currentIm);
[aRe, aIm] = radia.aFromSegmentsComplex(segments, obs, currentRe, currentIm);
verifySize(testCase, hRe, [2, 3]);
verifySize(testCase, aRe, [2, 3]);
verifyEqual(testCase, hIm, 2 * hRe, "RelTol", 1e-13);
verifyEqual(testCase, aIm, 2 * aRe, "RelTol", 1e-13);
verifyTrue(testCase, all(isfinite([hRe, hIm, aRe, aIm]), "all"));

vertices = reshape([0, 0, 0; 1, 0, 0; 0, 1, 0], 1, 3, 3);
surfaceCurrentRe = [0, 0, 1];
surfaceCurrentIm = [0, 1, 0];
[bRe, bIm] = radia.bFromTrianglesComplex( ...
    vertices, surfaceCurrentRe, surfaceCurrentIm, [0.2, 0.3, 1.0]);
[surfaceARe, surfaceAIm] = radia.aFromTrianglesComplex( ...
    vertices, surfaceCurrentRe, surfaceCurrentIm, [0.2, 0.3, 1.0]);
verifySize(testCase, bRe, [1, 3]);
verifySize(testCase, surfaceARe, [1, 3]);
verifyTrue(testCase, all(isfinite([bRe, bIm, surfaceARe, surfaceAIm]), "all"));
ref = py.importlib.import_module("radia._radia_pybind");
segmentPotential = py.getattr(ref, "_AFromSegmentsComplex");
trianglePotential = py.getattr(ref, "_AFromTrianglesComplex");
triangleField = py.getattr(ref, "_BFromTrianglesComplex");
pySegments = py.numpy.asarray(segments).reshape(int32(1), int32(2), int32(3));
pyCurrentRe = py.numpy.asarray(currentRe).reshape(int32(1));
pyCurrentIm = py.numpy.asarray(currentIm).reshape(int32(1));
expected = segmentPotential(pySegments, py.numpy.asarray(obs), pyCurrentRe, pyCurrentIm, int32(1));
verifyEqual(testCase, aRe, double(expected{1}));
verifyEqual(testCase, aIm, double(expected{2}));
pyVertices = py.numpy.asarray(vertices).reshape(int32(1), int32(3), int32(3));
pyRe = py.numpy.asarray(surfaceCurrentRe).reshape(int32(1), int32(3));
pyIm = py.numpy.asarray(surfaceCurrentIm).reshape(int32(1), int32(3));
pyObservation = py.numpy.asarray([0.2, 0.3, 1.0]).reshape(int32(1), int32(3));
expected = trianglePotential(pyVertices, pyRe, pyIm, pyObservation, int32(1));
verifyEqual(testCase, surfaceARe, reshape(double(expected{1}), 1, 3));
verifyEqual(testCase, surfaceAIm, reshape(double(expected{2}), 1, 3));
expected = triangleField(pyVertices, pyRe, pyIm, pyObservation, int32(1));
verifyEqual(testCase, bRe, reshape(double(expected{1}), 1, 3));
verifyEqual(testCase, bIm, reshape(double(expected{2}), 1, 3));
end

function testBEMGalerkinKernels(testCase)
% Guards: P1/P2 index and quadratic node layout on noncoplanar faces.
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
triangles = int64([0, 1, 2; 0, 3, 1]);
first = vertices(double(triangles(:,1)) + 1,:);
second = vertices(double(triangles(:,2)) + 1,:);
third = vertices(double(triangles(:,3)) + 1,:);
p2Nodes = [first, second, third, (first + second)/2, ...
    (second + third)/2, (third + first)/2];

[SL, DL] = radia.assembleSldlGalerkin(vertices, triangles, p2Nodes, 3, 2, 1);
verifySize(testCase, SL, [4, 4]);
verifySize(testCase, DL, [4, 4]);
verifyTrue(testCase, all(isfinite([SL, DL]), "all"));
verifyGreaterThan(testCase, trace(SL), 0);

dofs = int64([0, 1, 2, 4, 5, 6; 0, 3, 1, 7, 8, 4]);
[SLp2, DLp2] = radia.assembleSldlGalerkinP2( ...
    vertices, triangles, p2Nodes, dofs, 9, 3, 2, 1);
verifySize(testCase, SLp2, [9, 9]);
verifySize(testCase, DLp2, [9, 9]);
verifyTrue(testCase, all(isfinite([SLp2, DLp2]), "all"));
verifyGreaterThan(testCase, trace(SLp2), 0);
ref = py.importlib.import_module("radia._radia_pybind");
linear = py.getattr(ref, "_AssembleSLDL_Galerkin");
quadratic = py.getattr(ref, "_AssembleSLDL_Galerkin_P2");
pyVertices = py.numpy.asarray(vertices);
pyTriangles = py.numpy.asarray(triangles);
pyNodes = py.numpy.asarray(p2Nodes).reshape(int32(2), int32(6), int32(3));
pyDofs = py.numpy.asarray(dofs);
expected = linear(pyVertices, pyTriangles, pyNodes, int32(3), int32(2), int32(1));
verifyEqual(testCase, SL, double(expected{1}));
verifyEqual(testCase, DL, double(expected{2}));
expected = quadratic(pyVertices, pyTriangles, pyNodes, pyDofs, ...
    int32(9), int32(3), int32(2), int32(1));
verifyEqual(testCase, SLp2, double(expected{1}));
verifyEqual(testCase, DLp2, double(expected{2}));
end

function testEnergyStopLifecycle(testCase)
% Guards: Energy Stop Lifecycle.
before = radia.apiInfo();
material = radia.EnergyStopMaterial( ...
    0.2, {[0, 0; 0.2, 1000]}, Alpha=5, Gamma=0, BMax=1);
created = radia.apiInfo();
verifyEqual(testCase, created.handle_count, before.handle_count + 1);
verifyEqual(testCase, material.StateSize, 6);

B = [0.05, 0, 0; 0.15, 0.02, 0; 0.25, 0.03, 0.01];
states = repmat(material.state0(), size(B, 1), 1);
H = material.forward(B, states);
newStates = material.commit(B, states);
energy = material.storedEnergy(B, states);
verifySize(testCase, H, [3, 3]);
verifySize(testCase, newStates, [3, 6]);
verifySize(testCase, energy, [3, 1]);
verifyTrue(testCase, all(isfinite(H), "all"));
verifyTrue(testCase, all(isfinite(newStates), "all"));
verifyGreaterThanOrEqual(testCase, min(energy), 0);
ref = py.importlib.import_module("radia._radia_pybind");
factory = py.getattr(ref, "_EnergyStopMaterial");
oracle = factory(py.numpy.asarray(0.2).reshape(int32(1)), ...
    py.numpy.asarray([0, 0.2]), py.numpy.asarray([0, 1000]), ...
    py.numpy.asarray(int32([0, 2])), py.numpy.asarray(0.0).reshape(int32(1)), 5.0, 1.0);
verifyEqual(testCase, material.state0(), reshape(double(oracle.state0()), 1, []));
pyB = py.numpy.asarray(B);
pyStates = py.numpy.asarray(states);
verifyEqual(testCase, H, double(oracle.forward_batch(pyB, pyStates)));
verifyEqual(testCase, newStates, double(oracle.commit_batch(pyB, pyStates)));
verifyEqual(testCase, energy, reshape(double(oracle.stored_energy_batch(pyB, pyStates)), [], 1));

delete(material);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testPlanarChargeKernels(testCase)
% Guards: Planar Charge Kernels.
Xq = [0, 0; 1, 0];
Q = [1; -0.5];
P = [0.25, 0.5; 2, 0.2];
H = radia.planarChargeField(Xq, Q, P);
Az = radia.planarChargeAz(Xq, Q, P);
torque = radia.planarMaxwellTorqueCircle(Xq, Q, 3, [0.1, 0.2], [0, 0], 64);
force = radia.planarMaxwellForceCircle(Xq, Q, 3, [0.1, 0.2], [0, 0], 64);
verifySize(testCase, H, [2, 2]);
verifySize(testCase, Az, [2, 1]);
verifySize(testCase, force, [1, 2]);
verifyTrue(testCase, all(isfinite([H(:); Az(:); torque; force(:)])));
ref = py.importlib.import_module("radia._radia_pybind");
xq = py.numpy.asarray(Xq);
q = py.numpy.asarray(Q.');
p = py.numpy.asarray(P);
verifyEqual(testCase, H, double(ref.PlanarChargeField(xq, q, p)));
verifyEqual(testCase, Az, reshape(double(ref.PlanarChargeAz(xq, q, p)), [], 1));
persistentEvaluator = radia.PlanarFieldEvaluator.create(Xq, Q);
cleanup = onCleanup(@() delete(persistentEvaluator));
verifyEqual(testCase, persistentEvaluator.field(P), double(ref.PlanarChargeField(xq, q, p)));
verifyEqual(testCase, persistentEvaluator.az(P), reshape(double(ref.PlanarChargeAz(xq, q, p)), [], 1));
verifyEqual(testCase, torque, double(ref.PlanarMaxwellTorqueCircle( ...
    xq, q, 3.0, 0.1, 0.2, int32(64), 0.0, 0.0)));
verifyEqual(testCase, force, reshape(double(ref.PlanarMaxwellForceCircle( ...
    xq, q, 3.0, 0.1, 0.2, int32(64), 0.0, 0.0)), 1, []));
end

function testEquivalenceSourceKernels(testCase)
% Guards: Equivalence Source Kernels.
centroids = [0, 0, 0];
normals = [0, 0, 1];
areas = 1;
Hsurf = [0, 0, 1];
obs = [0, 0, 2; 0.5, 0, 1.5];
H = radia.equivalenceSourceStaticH(centroids, normals, areas, Hsurf, obs);
verifySize(testCase, H, [2, 3]);
verifyTrue(testCase, all(isfinite(H), "all"));

EreSurf = [1, 0, 0];
EimSurf = [0.1, 0, 0];
HreSurf = [0, 1, 0];
HimSurf = [0, 0.1, 0];
[Ere, Eim, Hre, Him] = radia.equivalenceSourceHarmonic( ...
    centroids, normals, areas, EreSurf, EimSurf, HreSurf, HimSurf, obs, 1e6);
verifySize(testCase, Ere, [2, 3]);
verifySize(testCase, Eim, [2, 3]);
verifySize(testCase, Hre, [2, 3]);
verifySize(testCase, Him, [2, 3]);
verifyTrue(testCase, all(isfinite([Ere, Eim, Hre, Him]), "all"));
ref = py.importlib.import_module("radia._radia_pybind");
staticField = py.getattr(ref, "_EquivalenceSourceStaticH");
harmonic = py.getattr(ref, "_EquivalenceSourceHarmonic");
pyCentroids = py.numpy.asarray(centroids).reshape(int32(1), int32(3));
pyNormals = py.numpy.asarray(normals).reshape(int32(1), int32(3));
pyAreas = py.numpy.asarray(areas).reshape(int32(1));
pyObs = py.numpy.asarray(obs);
pyHsurf = py.numpy.asarray(Hsurf).reshape(int32(1), int32(3));
verifyEqual(testCase, H, double(staticField(pyCentroids, pyNormals, pyAreas, ...
    pyHsurf, pyObs, int32(1))));
pyEre = py.numpy.asarray(EreSurf).reshape(int32(1), int32(3));
pyEim = py.numpy.asarray(EimSurf).reshape(int32(1), int32(3));
pyHre = py.numpy.asarray(HreSurf).reshape(int32(1), int32(3));
pyHim = py.numpy.asarray(HimSurf).reshape(int32(1), int32(3));
expected = harmonic(pyCentroids, pyNormals, pyAreas, pyEre, pyEim, ...
    pyHre, pyHim, pyObs, 1e6, int32(1));
verifyEqual(testCase, Ere, double(expected{1}));
verifyEqual(testCase, Eim, double(expected{2}));
verifyEqual(testCase, Hre, double(expected{3}));
verifyEqual(testCase, Him, double(expected{4}));
end

function testStreamACATSVD(testCase)
% Guards: Stream ACATSVD.
leftCoordinate = linspace(-0.8, 0.9, 7).';
rightCoordinate = linspace(-0.7, 0.85, 5).';
left = [ones(7,1), leftCoordinate, leftCoordinate.^2];
right = [ones(5,1), rightCoordinate, rightCoordinate.^2];
matrix = left * right.';
[U, singularValues, V, acaRank] = radia.stream.acaTsvd( ...
    matrix, 3, MaxRank=5, AcaTolerance=1e-12);
reconstructed = U * diag(singularValues) * V.';
ref = py.importlib.import_module("radia._radia_pybind");
decompose = py.getattr(ref, "_stream_aca_tsvd");
entry = pyrun("entry = lambda i, j, matrix=matrix: float(matrix[i, j])", ...
    "entry", matrix=py.numpy.asarray(matrix));
expected = decompose(int32(7), int32(5), entry, int32(3), int32(5), 1e-12);
verifyEqual(testCase, U, double(expected{1}));
verifyEqual(testCase, singularValues, reshape(double(expected{2}), [], 1));
verifyEqual(testCase, V, double(expected{3}));
verifyEqual(testCase, acaRank, double(expected{4}));
verifyGreaterThanOrEqual(testCase, acaRank, 3);
verifySize(testCase, U, [7,3]);
verifySize(testCase, V, [5,3]);
verifyLessThan(testCase, norm(reconstructed-matrix, "fro") / ...
    norm(matrix, "fro"), 2e-11);
end
