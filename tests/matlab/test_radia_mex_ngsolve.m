function tests = test_radia_mex_ngsolve
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, true);
end

function testNGSolveSpacesP1ToP6(testCase)
% Guards: NG Solve Spaces P1 To P6.
expectedHCurl = [6, 14, 29, 53, 88, 136];
expectedHDiv = [12, 30, 60, 105, 168, 252];
actualHCurl = zeros(1, 6);
actualHDiv = zeros(1, 6);
for order = 1:6
    info = radia.spaceInfo(testCase.TestData.meshPath, order);
    actualHCurl(order) = info.hcurl_ndof;
    actualHDiv(order) = info.hdiv_ndof;
end
verifyEqual(testCase, actualHCurl, expectedHCurl);
verifyEqual(testCase, actualHDiv, expectedHDiv);
canonical = radia.ngsolve.space_info(testCase.TestData.meshPath, 2);
verifyEqual(testCase, canonical.hcurl_ndof, expectedHCurl(2));
verifyEqual(testCase, canonical.hdiv_ndof, expectedHDiv(2));
end

function testNGSolveMatrixDump(testCase)
% Guards: NG Solve Matrix Dump.
meshPath = testCase.TestData.meshPath;
[hcurlMass, hcurlInfo] = radia.ngsolveMatrix(meshPath, "hcurl", 2, "mass");
[canonicalMass, canonicalInfo] = radia.ngsolve.matrix_dump( ...
    meshPath, "hcurl", 2, "mass");
verifyEqual(testCase, canonicalMass, hcurlMass);
verifyEqual(testCase, canonicalInfo.dof_count, hcurlInfo.dof_count);
verifyEqual(testCase, size(hcurlMass), [14, 14]);
verifyEqual(testCase, hcurlInfo.dof_count, 14);
verifyEqual(testCase, hcurlInfo.shape, [14, 14]);
verifyEqual(testCase, hcurlInfo.nonzero_nze, nnz(hcurlMass));
verifyLessThan(testCase, norm(hcurlMass - hcurlMass', "fro"), 1e-12);
verifyTrue(testCase, all(isfinite(nonzeros(hcurlMass))));

hcurlCurlCurl = radia.ngsolveMatrix(meshPath, "hcurl", 1, "stiffness");
verifyEqual(testCase, size(hcurlCurlCurl), [6, 6]);
verifyTrue(testCase, issymmetric(hcurlCurlCurl));

hdivMass = radia.ngsolveMatrix(meshPath, "hdiv", 2, "mass");
verifyEqual(testCase, size(hdivMass), [30, 30]);
verifyLessThan(testCase, norm(hdivMass - hdivMass', "fro"), 1e-12);

hdivDivDiv = radia.ngsolveMatrix(meshPath, "hdiv", 1, "divdiv");
verifyEqual(testCase, size(hdivDivDiv), [12, 12]);
verifyLessThan(testCase, norm(hdivDivDiv - hdivDivDiv', "fro"), 1e-12);

h1Stiffness = radia.ngsolveMatrix(meshPath, "h1", 2, "stiffness");
verifyEqual(testCase, size(h1Stiffness), [10, 10]);
verifyLessThan(testCase, norm(h1Stiffness - h1Stiffness', "fro"), 1e-12);

h1Mass = radia.ngsolveMatrix(meshPath, "h1", 2, "mass");
verifyEqual(testCase, size(h1Mass), [10, 10]);
verifyLessThan(testCase, norm(h1Mass - h1Mass', "fro"), 1e-12);
end

function testPersistentNGSolveMeshSpaceFormMatrix(testCase)
% Guards: Persistent NG Solve Mesh Space Form Matrix.
before = radia.apiInfo();
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
space = radia.ngsolve.FESpace.create(mesh, "hcurl", 2);
form = radia.ngsolve.BilinearForm.create(space, "mass");
matrix = form.matrix();

meshInfo = mesh.info();
spaceInfo = space.info();
formInfo = form.info();
matrixInfo = matrix.info();
verifyEqual(testCase, meshInfo.dimension, 3);
verifyEqual(testCase, meshInfo.vertices, 4);
verifyEqual(testCase, meshInfo.elements, 1);
verifyEqual(testCase, spaceInfo.dof_count, 14);
verifyEqual(testCase, space.DofCount, 14);
verifyEqual(testCase, formInfo.rows, 14);
verifyEqual(testCase, matrixInfo.rows, 14);
verifyEqual(testCase, matrixInfo.cols, 14);
verifyTrue(testCase, matrixInfo.is_sparse);
verifyTrue(testCase, matrix.IsSparse);

triplets = matrix.values();
reference = radia.ngsolve.matrix_dump( ...
    testCase.TestData.meshPath, "hcurl", 2, "mass");
nativeSparse = matrix.sparse();
verifyEqual(testCase, nativeSparse, reference, "AbsTol", 1e-12);
verifyEqual(testCase, triplets.shape, [14, 14]);
verifyEqual(testCase, triplets.nonzero_nze, nnz(reference));
verifyEqual(testCase, sparse(triplets.row, triplets.col, triplets.values, ...
    14, 14), reference, "AbsTol", 1e-12);

input = matrix.vector();
inputValues = (1:14).';
input.setValues(inputValues);
output = matrix.matvec(input);
verifyEqual(testCase, output.values(), reference * inputValues, ...
    "AbsTol", 1e-11);

inverse = matrix.inverse();
solution = inverse.matvec(input);
verifyEqual(testCase, solution.values(), reference \ inputValues, ...
    "RelTol", 1e-9, "AbsTol", 1e-11);

delete(solution);
delete(inverse);
delete(output);
delete(input);
delete(matrix);
delete(form);
delete(space);
delete(mesh);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testChargeGramDirectNGSolveMassRegistration(testCase)
% Guards: Charge Gram Direct NG Solve Mass Registration.
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
meshCleanup = onCleanup(@() delete(mesh));
space = radia.ngsolve.FESpace.create(mesh, "hcurl", 2);
spaceCleanup = onCleanup(@() delete(space));
form = radia.ngsolve.BilinearForm.create(space, "mass");
formCleanup = onCleanup(@() delete(form));
matrix = form.matrix();
matrixCleanup = onCleanup(@() delete(matrix));

n = matrix.Rows;
manager = radia.HACApKChargeGram([(0:n-1).', zeros(n,2)], ones(n,1), zeros(n,1));
managerCleanup = onCleanup(@() delete(manager));
manager.configureGeometryMassMatrixNGSolve(matrix);
manager.configureMassMatrixNGSolve(matrix);

x = sin((1:n).');
nativeInput = matrix.vector();
inputCleanup = onCleanup(@() delete(nativeInput));
nativeInput.setValues(x);
nativeOutput = matrix.matvec(nativeInput);
outputCleanup = onCleanup(@() delete(nativeOutput));
expected = nativeOutput.values();
clear outputCleanup inputCleanup matrixCleanup formCleanup spaceCleanup meshCleanup

verifyEqual(testCase, manager.applyConfiguredGeometryMass(x), expected, ...
    "AbsTol", 2e-12);
verifyEqual(testCase, manager.applyConfiguredMassRiesz(expected), x, ...
    "RelTol", 2e-10, "AbsTol", 2e-11);
info = manager.operatorInfo();
verifyTrue(testCase, info.mass_matrix_configured);
verifyTrue(testCase, info.geometry_mass_configured);
verifyEqual(testCase, info.n_face, n);
clear managerCleanup
end

function testPersistentNGSolveCoefficientBilinearForms(testCase)
% Guards: Persistent NG Solve Coefficient Bilinear Forms.
before = radia.apiInfo();
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
coefficient = radia.ngsolve.CoefficientFunction.constant(2.5);

h1 = radia.ngsolve.FESpace.create(mesh, "h1", 2);
hcurl = radia.ngsolve.FESpace.create(mesh, "hcurl", 1);
hdiv = radia.ngsolve.FESpace.create(mesh, "hdiv", 1);

h1Base = radia.ngsolve.BilinearForm.create(h1, "mass");
h1Weighted = radia.ngsolve.BilinearForm.createFromCoefficient( ...
    h1, "mass", coefficient);
hcurlBase = radia.ngsolve.BilinearForm.create(hcurl, "mass");
hcurlWeighted = radia.ngsolve.BilinearForm.createFromCoefficient( ...
    hcurl, "mass", coefficient);
hdivBase = radia.ngsolve.BilinearForm.create(hdiv, "mass");
hdivWeighted = radia.ngsolve.BilinearForm.createFromCoefficient( ...
    hdiv, "mass", coefficient);
h1Boundary = radia.ngsolve.BilinearForm.createBoundaryFromCoefficient( ...
    h1, coefficient, Label="h1_boundary_mass");
hcurlBoundary = radia.ngsolve.BilinearForm.createBoundaryFromCoefficient( ...
    hcurl, coefficient, Label="hcurl_boundary_mass");
hdivBoundary = radia.ngsolve.BilinearForm.createBoundaryFromCoefficient( ...
    hdiv, coefficient, Label="hdiv_boundary_mass");

h1BaseMatrix = h1Base.matrix();
h1WeightedMatrix = h1Weighted.matrix();
hcurlBaseMatrix = hcurlBase.matrix();
hcurlWeightedMatrix = hcurlWeighted.matrix();
hdivBaseMatrix = hdivBase.matrix();
hdivWeightedMatrix = hdivWeighted.matrix();
h1BoundaryMatrix = h1Boundary.matrix();
hcurlBoundaryMatrix = hcurlBoundary.matrix();
hdivBoundaryMatrix = hdivBoundary.matrix();
verifyEqual(testCase, string(h1Weighted.info().form), "mass");
verifyEqual(testCase, h1WeightedMatrix.sparse(), ...
    2.5 * h1BaseMatrix.sparse(), "AbsTol", 1e-12);
verifyEqual(testCase, hcurlWeightedMatrix.sparse(), ...
    2.5 * hcurlBaseMatrix.sparse(), "AbsTol", 1e-12);
verifyEqual(testCase, hdivWeightedMatrix.sparse(), ...
    2.5 * hdivBaseMatrix.sparse(), "AbsTol", 1e-12);
verifyEqual(testCase, string(h1Boundary.info().form), "boundary_coefficient");
verifyGreaterThan(testCase, norm(h1BoundaryMatrix.sparse(), "fro"), 0);
verifyGreaterThan(testCase, norm(hcurlBoundaryMatrix.sparse(), "fro"), 0);
verifyGreaterThan(testCase, norm(hdivBoundaryMatrix.sparse(), "fro"), 0);
oracle = matlabMexOracle();
references = {h1BoundaryMatrix, hcurlBoundaryMatrix, hdivBoundaryMatrix};
spaces = ["h1", "hcurl", "hdiv"];
orders = [2, 1, 1];
for k = 1:numel(spaces)
    reference = oracle.boundary_forms(char(testCase.TestData.meshPath), ...
        char(spaces(k)), int32(orders(k)));
    verifyEqual(testCase, full(references{k}.sparse()), double(reference{1}), "AbsTol", 1e-12);
end

delete(h1WeightedMatrix);
delete(h1BaseMatrix);
delete(hcurlWeightedMatrix);
delete(hcurlBaseMatrix);
delete(hdivWeightedMatrix);
delete(hdivBaseMatrix);
delete(h1BoundaryMatrix);
delete(hcurlBoundaryMatrix);
delete(hdivBoundaryMatrix);
delete(h1Weighted);
delete(h1Base);
delete(hcurlWeighted);
delete(hcurlBase);
delete(hdivWeighted);
delete(hdivBase);
delete(h1Boundary);
delete(hcurlBoundary);
delete(hdivBoundary);
delete(h1);
delete(hcurl);
delete(hdiv);
delete(coefficient);
delete(mesh);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testPersistentNGSolveComplexBilinearForms(testCase)
% Guards: Persistent NG Solve Complex Bilinear Forms.
before = radia.apiInfo();
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
coefficient = radia.ngsolve.CoefficientFunction.constant(2.5 + 0.5i);
space = radia.ngsolve.FESpace.create(mesh, "h1", 2, Complex=true);
base = radia.ngsolve.BilinearForm.create(space, "mass");
weighted = radia.ngsolve.BilinearForm.createFromCoefficient( ...
    space, "mass", coefficient);
boundary = radia.ngsolve.BilinearForm.createBoundaryFromCoefficient( ...
    space, coefficient, Label="complex_boundary_mass");
baseMatrix = base.matrix();
weightedMatrix = weighted.matrix();
boundaryMatrix = boundary.matrix();

verifyTrue(testCase, base.info().is_complex);
verifyTrue(testCase, baseMatrix.IsComplex);
verifyTrue(testCase, weightedMatrix.IsComplex);
verifyTrue(testCase, boundaryMatrix.IsComplex);
baseTriplets = baseMatrix.values();
weightedTriplets = weightedMatrix.values();
verifyTrue(testCase, ~isreal(baseTriplets.values));
verifyEqual(testCase, weightedTriplets.values, ...
    (2.5 + 0.5i) * baseTriplets.values, "AbsTol", 1e-12);
verifyGreaterThan(testCase, norm(boundaryMatrix.sparse(), "fro"), 0);

A = baseMatrix.sparse();
x = baseMatrix.vector();
xValues = (1:baseMatrix.Cols).' + 1i * (baseMatrix.Cols:-1:1).';
x.setValues(xValues);
y = baseMatrix.matvec(x);
verifyEqual(testCase, y.values(), A * xValues, "AbsTol", 1e-11);

complexSolver = radia.ngsolve.Solver.create( ...
    baseMatrix, "gmres", Tolerance=1e-11, MaxSteps=100);
complexRhs = baseMatrix.vector();
complexRhs.setValues(xValues);
complexSolution = complexSolver.solve(complexRhs);
complexCheck = baseMatrix.matvec(complexSolution);
verifyEqual(testCase, complexCheck.values(), xValues, ...
    "RelTol", 1e-8, "AbsTol", 1e-10);

constantForm = radia.ngsolve.LinearForm.create( ...
    space, "constant", Value=1.25 + 0.75i);
coefficientForm = radia.ngsolve.LinearForm.createFromCoefficient( ...
    space, coefficient);
constantRhs = constantForm.vector();
coefficientRhs = coefficientForm.vector();
verifyTrue(testCase, constantForm.info().is_complex);
verifyTrue(testCase, coefficientForm.info().is_complex);
verifyTrue(testCase, ~isreal(constantRhs.values()));
verifyTrue(testCase, ~isreal(coefficientRhs.values()));
verifyGreaterThan(testCase, norm(constantRhs.values()), 0);
verifyGreaterThan(testCase, norm(coefficientRhs.values()), 0);

delete(coefficientRhs);
delete(constantRhs);
delete(coefficientForm);
delete(constantForm);
delete(y);
delete(x);
delete(complexCheck);
delete(complexSolution);
delete(complexRhs);
delete(complexSolver);
delete(weightedMatrix);
delete(baseMatrix);
delete(boundaryMatrix);
delete(weighted);
delete(base);
delete(boundary);
delete(space);
delete(coefficient);
delete(mesh);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testPersistentNGSolveNativeKrylovSolver(testCase)
% Guards: Persistent NG Solve Native Krylov Solver.
before = radia.apiInfo();
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
space = radia.ngsolve.FESpace.create(mesh, "h1", 2);
form = radia.ngsolve.BilinearForm.create(space, "mass");
matrix = form.matrix();
rhs = matrix.vector();
rhsValues = (1:matrix.Rows).';
rhs.setValues(rhsValues);
solver = radia.ngsolve.Solver.create( ...
    matrix, "cg", Tolerance=1e-11, MaxSteps=100);
solverInfo = solver.info();
verifyEqual(testCase, string(solverInfo.method), "cg");
verifyFalse(testCase, solverInfo.is_complex);
solution = solver.solve(rhs);
check = matrix.matvec(solution);
verifyEqual(testCase, check.values(), rhsValues, ...
    "RelTol", 1e-8, "AbsTol", 1e-10);
verifyGreaterThan(testCase, solver.info().steps, 0);

preconditioner = matrix.inverse();
preconditionedSolver = radia.ngsolve.Solver.create( ...
    matrix, "cg", Tolerance=1e-11, MaxSteps=20, ...
    Preconditioner=preconditioner);
preconditionedInfo = preconditionedSolver.info();
verifyTrue(testCase, preconditionedInfo.has_preconditioner);
preconditionedSolution = preconditionedSolver.solve(rhs);
preconditionedCheck = matrix.matvec(preconditionedSolution);
verifyEqual(testCase, preconditionedCheck.values(), rhsValues, ...
    "RelTol", 1e-8, "AbsTol", 1e-10);

delete(preconditionedCheck);
delete(preconditionedSolution);
delete(preconditionedSolver);
delete(preconditioner);
delete(check);
delete(solution);
delete(solver);
delete(rhs);
delete(matrix);
delete(form);
delete(space);
delete(mesh);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testPersistentNGSolveGridFunctionAndLinearForm(testCase)
% Guards: Persistent NG Solve Grid Function And Linear Form.
before = radia.apiInfo();
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
space = radia.ngsolve.FESpace.create(mesh, "h1", 2);
gridFunction = radia.ngsolve.GridFunction.fromFESpace( ...
    space, Name="temperature");
gridInfo = gridFunction.info();
verifyEqual(testCase, string(gridInfo.name), "temperature");
verifyEqual(testCase, gridInfo.dof_count, space.DofCount);

linearForm = radia.ngsolve.LinearForm.create( ...
    space, "constant", Value=2.0, Label="rhs");
linearInfo = linearForm.info();
verifyEqual(testCase, string(linearInfo.source), "constant");
verifyEqual(testCase, string(linearInfo.label), "rhs");
verifyEqual(testCase, linearInfo.size, space.DofCount);
rhs = linearForm.vector();
verifyTrue(testCase, rhs.IsView);
rhsValues = rhs.values();
verifySize(testCase, rhsValues, [space.DofCount, 1]);
verifyTrue(testCase, all(isfinite(rhsValues)));
verifyGreaterThan(testCase, norm(rhsValues), 0);

gridValues = (1:space.DofCount).';
gridFunction.setVector(gridValues);
verifyEqual(testCase, gridFunction.vector(), gridValues);
delete(linearForm);
verifyEqual(testCase, rhs.values(), rhsValues, "AbsTol", 1e-12);

delete(rhs);
delete(gridFunction);
delete(space);
delete(mesh);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testNGSolveCoefficientAndGridFunctionObjects(testCase)
% Guards: NG Solve Coefficient And Grid Function Objects.
meshPath = testCase.TestData.meshPath;
before = radia.apiInfo();

scalar = radia.ngsolve.CoefficientFunction.constant(2.5);
scalarInfo = scalar.info();
verifyEqual(testCase, scalarInfo.dimension, 1);
verifyEmpty(testCase, scalarInfo.dimensions);
verifyFalse(testCase, scalarInfo.is_complex);
samplePoints = [0.1, 0.2, 0.3; 0.2, 0.1, 0.1];
verifyEqual(testCase, scalar.evaluate(meshPath, samplePoints), ...
    2.5 * ones(2, 1), "AbsTol", 1e-12);

vector = radia.ngsolve.CoefficientFunction.constant([1; 2; 3]);
vectorInfo = vector.info();
verifyEqual(testCase, vectorInfo.dimension, 3);
verifyEqual(testCase, vectorInfo.dimensions, 3);
verifyFalse(testCase, vectorInfo.is_complex);

sumCoefficient = scalar + scalar;
scaledCoefficient = 4.0 * scalar;
verifyEqual(testCase, sumCoefficient.info().dimension, 1);
verifyEqual(testCase, scaledCoefficient.info().dimension, 1);

gridFunction = radia.ngsolve.GridFunction.create(meshPath, "h1", 2);
gridInfo = gridFunction.info();
verifyEqual(testCase, gridInfo.dof_count, 10);
verifyEqual(testCase, gridFunction.DofCount, 10);
verifyEqual(testCase, string(gridFunction.Space), "h1");
verifySize(testCase, gridFunction.vector(), [10, 1]);

values = (1:10).';
gridFunction.setVector(values);
verifyEqual(testCase, gridFunction.vector(), values);

vectorView = gridFunction.vectorHandle();
vectorInfo = vectorView.info();
verifyEqual(testCase, vectorInfo.size, 10);
verifyTrue(testCase, vectorInfo.is_view);
verifyEqual(testCase, vectorInfo.component, 1);
verifyEqual(testCase, vectorView.values(), values);

workVector = vectorView.copy();
verifyFalse(testCase, workVector.IsView);
workVector.setZero();
verifyEqual(testCase, workVector.norm(), 0, "AbsTol", 1e-14);
workVector.axpy(2.0, vectorView);
verifyEqual(testCase, workVector.values(), 2.0 * values, "AbsTol", 1e-12);
verifyEqual(testCase, workVector.norm(), 2.0 * norm(values), "AbsTol", 1e-12);
verifyEqual(testCase, workVector.dot(vectorView), 2.0 * sum(values.^2), ...
    "AbsTol", 1e-12);
vectorView.scale(0.5);
verifyEqual(testCase, gridFunction.vector(), 0.5 * values, "AbsTol", 1e-12);

gridFunction.interpolate(scalar);
% NGSolve's H1 interpolation assigns the nodal DoFs; the remaining
% high-order DoFs are intentionally left at their previous zero state.
interpolated = gridFunction.vector();
verifyEqual(testCase, interpolated(1:4), 2.5 * ones(4, 1), ...
    "AbsTol", 1e-12);
verifyEqual(testCase, interpolated(5:10), zeros(6, 1), ...
    "AbsTol", 1e-12);

complexGridFunction = radia.ngsolve.GridFunction.create( ...
    meshPath, "h1", 1, Complex=true);
complexInfo = complexGridFunction.info();
verifyTrue(testCase, complexInfo.is_complex);
complexValues = (1:complexInfo.dof_count).' + ...
    1i * (complexInfo.dof_count:-1:1).';
complexGridFunction.setVector(complexValues);
verifyEqual(testCase, complexGridFunction.vector(), complexValues);
complexVector = complexGridFunction.vectorHandle();
complexWork = complexVector.copy();
verifyEqual(testCase, complexWork.values(), complexValues);
verifyEqual(testCase, complexWork.norm(), norm(complexValues), "AbsTol", 1e-12);
verifyEqual(testCase, complexWork.dot(complexWork), ...
    sum(complexValues .* complexValues), "AbsTol", 1e-12);
verifyEqual(testCase, complexWork.dot(complexWork, Conjugate=true), ...
    sum(abs(complexValues).^2), "AbsTol", 1e-12);

gridCoefficient = gridFunction.asCoefficient();
gridCoefficientInfo = gridCoefficient.info();
verifyEqual(testCase, gridCoefficientInfo.dimension, 1);
verifyFalse(testCase, gridCoefficientInfo.is_complex);

delete(gridCoefficient);
delete(workVector);
delete(vectorView);
delete(complexWork);
delete(complexVector);
delete(complexGridFunction);
retainedView = gridFunction.vectorHandle();
delete(gridFunction);
verifyEqual(testCase, retainedView.values(), interpolated, "AbsTol", 1e-12);
delete(retainedView);
delete(scaledCoefficient);
delete(sumCoefficient);
delete(vector);
delete(scalar);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testPersistentNGSolveCoefficientLinearForms(testCase)
% Guards: Persistent NG Solve Coefficient Linear Forms.
before = radia.apiInfo();
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
scalar = radia.ngsolve.CoefficientFunction.constant(2.5);
vector = radia.ngsolve.CoefficientFunction.constant([1; 2; 3]);
h1 = radia.ngsolve.FESpace.create(mesh, "h1", 2);
hcurl = radia.ngsolve.FESpace.create(mesh, "hcurl", 1);
hdiv = radia.ngsolve.FESpace.create(mesh, "hdiv", 1);

h1Form = radia.ngsolve.LinearForm.createFromCoefficient( ...
    h1, scalar, Label="h1_coefficient_rhs");
hcurlForm = radia.ngsolve.LinearForm.createFromCoefficient( ...
    hcurl, vector, Label="hcurl_coefficient_rhs");
hdivForm = radia.ngsolve.LinearForm.createFromCoefficient( ...
    hdiv, vector, Label="hdiv_coefficient_rhs");
h1BoundaryForm = radia.ngsolve.LinearForm.createBoundaryFromCoefficient( ...
    h1, scalar, Label="h1_boundary_rhs");
hcurlBoundaryForm = radia.ngsolve.LinearForm.createBoundaryFromCoefficient( ...
    hcurl, vector, Label="hcurl_boundary_rhs");
hdivBoundaryForm = radia.ngsolve.LinearForm.createBoundaryFromCoefficient( ...
    hdiv, vector, Label="hdiv_boundary_rhs");

verifyEqual(testCase, string(h1Form.info().source), "coefficient");
verifyEqual(testCase, h1Form.info().size, h1.DofCount);
verifyEqual(testCase, hcurlForm.info().size, hcurl.DofCount);
verifyEqual(testCase, hdivForm.info().size, hdiv.DofCount);
verifyEqual(testCase, string(h1BoundaryForm.info().source), "boundary_coefficient");
verifyEqual(testCase, h1BoundaryForm.info().size, h1.DofCount);
verifyEqual(testCase, hcurlBoundaryForm.info().size, hcurl.DofCount);
verifyEqual(testCase, hdivBoundaryForm.info().size, hdiv.DofCount);
verifyTrue(testCase, all(isfinite(h1Form.vector().values())));
verifyTrue(testCase, all(isfinite(hcurlForm.vector().values())));
verifyTrue(testCase, all(isfinite(hdivForm.vector().values())));
verifyTrue(testCase, all(isfinite(h1BoundaryForm.vector().values())));
verifyTrue(testCase, all(isfinite(hcurlBoundaryForm.vector().values())));
verifyTrue(testCase, all(isfinite(hdivBoundaryForm.vector().values())));
verifyGreaterThan(testCase, norm(h1Form.vector().values()), 0);
verifyGreaterThan(testCase, norm(hcurlForm.vector().values()), 0);
verifyGreaterThan(testCase, norm(hdivForm.vector().values()), 0);
verifyGreaterThan(testCase, norm(h1BoundaryForm.vector().values()), 0);
verifyGreaterThan(testCase, norm(hcurlBoundaryForm.vector().values()), 0);
verifyGreaterThan(testCase, norm(hdivBoundaryForm.vector().values()), 0);
oracle = matlabMexOracle();
references = {h1BoundaryForm, hcurlBoundaryForm, hdivBoundaryForm};
spaces = ["h1", "hcurl", "hdiv"];
orders = [2, 1, 1];
for k = 1:numel(spaces)
    reference = oracle.boundary_forms(char(testCase.TestData.meshPath), ...
        char(spaces(k)), int32(orders(k)));
    verifyEqual(testCase, references{k}.vector().values(), ...
        reshape(double(reference{2}), [], 1), "AbsTol", 1e-12);
end

delete(h1Form);
delete(hcurlForm);
delete(hdivForm);
delete(h1BoundaryForm);
delete(hcurlBoundaryForm);
delete(hdivBoundaryForm);
delete(h1);
delete(hcurl);
delete(hdiv);
delete(vector);
delete(scalar);
delete(mesh);
after = radia.apiInfo();
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testProjectedAndReducedNativeMatrices(testCase)
% Guards: Projected And Reduced Native Matrices.
mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
space = radia.ngsolve.FESpace.create(mesh, "h1", 1);
form = radia.ngsolve.BilinearForm.create(space, "mass");
parent = form.matrix();
parentValues = full(parent.sparse());
projection = [1, 0.1i; 0.2, 1; -0.3i, 0.4; 0.5, -0.2i];
projected = radia.ngsolve.Matrix.projected(parent, projection);
projectedValues = projection' * parentValues * projection;

x = projected.vector();
xValues = [1+0.2i; -0.4+0.7i];
x.setValues(xValues);
y = projected.matvec(x);
verifyEqual(testCase, y.values(), projectedValues*xValues, ...
    "AbsTol", 2e-13);

dense = diag([2+0.5i, 3-0.25i, 4]);
reduced = radia.ngsolve.Matrix.reducedBlock( ...
    dense, {projected}, [1,2], 0.35-0.1i);
verifyEqual(testCase, reduced.termCount(), 1);
reducedX = reduced.vector();
reducedValues = [0.5+0.25i; -0.75+0.1i; 1.25-0.2i];
reducedX.setValues(reducedValues);
reducedY = reduced.matvec(reducedX);
expected = dense*reducedValues;
expected(1:2) = expected(1:2) + ...
    (0.35-0.1i)*projectedValues*reducedValues(1:2);
verifyEqual(testCase, reducedY.values(), expected, "AbsTol", 3e-13);

preconditioner = reduced.diagonalPreconditioner();
preconditioned = preconditioner.matvec(reducedX);
verifyEqual(testCase, preconditioned.values(), ...
    diag(dense).^(-1).*reducedValues, "AbsTol", 2e-14);

delete(preconditioned); delete(preconditioner); delete(reducedY);
delete(reducedX); delete(reduced); delete(y); delete(x); delete(projected);
delete(parent); delete(form); delete(space); delete(mesh);
end

function testRadiaFieldCoefficientCacheAndVoxel(testCase)
% Guards: Radia Field Coefficient Cache And Voxel.
radia.UtiDelAll();
radiaCleanup = onCleanup(@() radia.UtiDelAll());
vertices = [0,0,0; 1,0,0; 0,1,0; 0,0,1];
object = radia.ObjTetrahedron(vertices, [0.2,-0.1,0.8]);
points = [0.15,0.20,0.10; 0.25,0.10,0.15];

field = radia.RadiaField(object, "b");
fieldCleanup = onCleanup(@() delete(field));
verifyEqual(testCase, field.evaluate(testCase.TestData.meshPath, points), ...
    radia.Fld(object, "b", points), "RelTol", 3e-13, "AbsTol", 2e-14);
field.prepareCache(points);
verifyEqual(testCase, field.cacheStats().size, 2);
field.evaluate(testCase.TestData.meshPath, points);
verifyGreaterThanOrEqual(testCase, field.cacheStats().hits, 2);
field.clearCache();
verifyFalse(testCase, field.cacheStats().enabled);

potential = radia.RadiaField(object, "phi");
potentialCleanup = onCleanup(@() delete(potential));
verifyEqual(testCase, potential.evaluate(testCase.TestData.meshPath, points), ...
    radia.Fld(object, "phi", points), "RelTol", 3e-13, "AbsTol", 2e-14);

mesh = radia.ngsolve.Mesh.create(testCase.TestData.meshPath);
meshCleanup = onCleanup(@() delete(mesh));
voxel = field.asVoxelCoefficient(mesh, 11);
voxelCleanup = onCleanup(@() delete(voxel));
gridPoint = [0.194,0.194,0.194];
verifyEqual(testCase, voxel.evaluate(testCase.TestData.meshPath, gridPoint), ...
    radia.Fld(object, "b", gridPoint), "RelTol", 3e-12, "AbsTol", 3e-13);
clear voxelCleanup meshCleanup potentialCleanup fieldCleanup radiaCleanup
end
