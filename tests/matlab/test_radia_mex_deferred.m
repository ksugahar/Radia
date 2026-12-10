function tests = test_radia_mex_deferred
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, true);
end

function testIHHandleCommandsAndLifecycle(testCase)
requireMexCommands(testCase, ["ih.eddy.create","ih.eddy.destroy","ih.eddy.output", ...
    "ih.thermal.create","ih.thermal.destroy","ih.thermal.output","ih.thermal.reset","ih.thermal.update"]);
% Guards: IH Handle Commands And Lifecycle.
commands = string(radia.internal.callMex('api.commands'));
required = [ ...
    "ih.eddy.create", "ih.eddy.output", "ih.eddy.destroy", ...
    "ih.thermal.create", "ih.thermal.output", "ih.thermal.update", ...
    "ih.thermal.reset", "ih.thermal.destroy"];
verifyTrue(testCase, all(ismember(required, commands)));

before = radia.apiInfo();
config = radia.simulink.makeIHNativeSmokeConfig();
eddy = radia.internal.callMex('ih.eddy.create', config);
eddyCleanup = onCleanup(@() destroyIHHandle('ih.eddy.destroy', eddy));
created = radia.apiInfo();
verifyEqual(testCase, created.ih_handle_count, before.ih_handle_count + 1);
verifyEqual(testCase, created.handle_count, before.handle_count + 1);

heat = radia.internal.callMex( ...
    'ih.eddy.output', eddy, 2.0, 0.0, config.initial_temperature_K);
verifyEqual(testCase, heat, 4.0, "AbsTol", 1e-13);

thermal = radia.internal.callMex('ih.thermal.create', config);
thermalCleanup = onCleanup( ...
    @() destroyIHHandle('ih.thermal.destroy', thermal));
created = radia.apiInfo();
verifyEqual(testCase, created.ih_handle_count, before.ih_handle_count + 2);
verifyError(testCase, ...
    @() radia.internal.callMex('ih.thermal.output', eddy), ...
    "radia:mex:Exception");
verifyError(testCase, ...
    @() radia.internal.callMex( ...
        'ih.eddy.output', thermal, 1.0, 0.0, config.initial_temperature_K), ...
    "radia:mex:Exception");

initial = radia.internal.callMex('ih.thermal.output', thermal);
verifyEqual(testCase, initial, config.initial_temperature_K, ...
    "AbsTol", 1e-13);
radia.internal.callMex('ih.thermal.update', thermal, heat, 293.15, 0.0);
advanced = radia.internal.callMex('ih.thermal.output', thermal);
verifyEqual(testCase, advanced, 293.55, "AbsTol", 1e-12);
radia.internal.callMex('ih.thermal.reset', thermal);
verifyEqual(testCase, ...
    radia.internal.callMex('ih.thermal.output', thermal), ...
    config.initial_temperature_K, "AbsTol", 1e-13);

radia.internal.callMex('ih.eddy.destroy', eddy);
verifyError(testCase, ...
    @() radia.internal.callMex( ...
        'ih.eddy.output', eddy, 1.0, 0.0, config.initial_temperature_K), ...
    "radia:mex:Exception");
radia.internal.callMex('ih.thermal.destroy', thermal);
clear thermalCleanup eddyCleanup
after = radia.apiInfo();
verifyEqual(testCase, after.ih_handle_count, before.ih_handle_count);
verifyEqual(testCase, after.handle_count, before.handle_count);
end

function testIHHandleCreateRejectsInvalidConfig(testCase)
requireMexCommands(testCase, ["ih.eddy.create","ih.thermal.create"]);
% Guards: IH Handle Create Rejects Invalid Config.
before = radia.apiInfo();
config = radia.simulink.makeIHNativeSmokeConfig();

invalid = config;
invalid.bh_mode = 'nonlinear';
verifyError(testCase, ...
    @() radia.internal.callMex('ih.eddy.create', invalid), ...
    "radia:mex:Exception");

invalid = config;
invalid.heat_cell_weights = 0;
verifyError(testCase, ...
    @() radia.internal.callMex('ih.eddy.create', invalid), ...
    "radia:mex:Exception");

invalid = config;
invalid.thermal_tolerance = 0;
verifyError(testCase, ...
    @() radia.internal.callMex('ih.thermal.create', invalid), ...
    "radia:mex:Exception");

invalid = config;
invalid.initial_temperature_K = 0;
verifyError(testCase, ...
    @() radia.internal.callMex('ih.thermal.create', invalid), ...
    "radia:mex:Exception");

invalid = config;
invalid.mass_row_ptr = [0; 2];
verifyError(testCase, ...
    @() radia.internal.callMex('ih.thermal.create', invalid), ...
    "radia:mex:Exception");

verifyEqual(testCase, radia.apiInfo().ih_handle_count, before.ih_handle_count);
end

function testNativeHCurlEddyBasis(testCase)
requireMexCommands(testCase, "hcurl.eddy.native_basis");
% Guards: Native H Curl Eddy Basis.
meshPath = testCase.TestData.meshPath;
[~, parent] = radia.ngsolve.matrix_dump(meshPath, "hcurl", 2, "mass");
ports = zeros(parent.dof_count, 3);
ports(1, 1) = 1;
ports(2, 2) = 1;

result = radia.ngsolve.hcurl_eddy_native_basis( ...
    meshPath, 2, ports, 2);
verifyEqual(testCase, result.dof_count, parent.dof_count);
verifySize(testCase, result.free_dofs, [1, parent.dof_count]);
verifyEqual(testCase, size(result.vectors, 1), parent.dof_count);
verifyEqual(testCase, result.rank, size(result.vectors, 2));
verifyGreaterThan(testCase, result.rank, 0);
verifyLessThan(testCase, result.orthogonality_error, 1e-10);
verifyEqual(testCase, string(result.operator), "mass+curlcurl");
verifyTrue(testCase, all(isfinite(result.vectors), "all"));
end

function testNativeHCurlEddyFosterModelProjection(testCase)
requireMexCommands(testCase, "hcurl.eddy.native_basis");
% Guards: Native H Curl Eddy Foster Model Projection.
meshPath = testCase.TestData.meshPath;
order = 6;
[parentMass, parentMassInfo] = radia.ngsolveMatrix( ...
    meshPath, "hcurl", order, "mass");
parentCurlCurl = radia.ngsolveMatrix(meshPath, "hcurl", order, "stiffness");
ports = zeros(parentMassInfo.dof_count, 2);
ports(1, 1) = 1;
ports(2, 2) = 1;

model = radia.ngsolve.hcurl_eddy_foster_model( ...
    meshPath, order, ports, 2, Conductivity=2.5, Reluctivity=3.0);
basis = model.native_basis;
V = basis.vectors;

verifyEqual(testCase, string(model.assembly_schema), ...
    "radia.hcurl.eddy_foster.native_diffusion.v1");
verifyEqual(testCase, model.state_order, basis.rank);
verifyEqual(testCase, model.port_count, size(ports, 2));
expectedMassGram = V' * parentMass * V;
expectedCurlCurlGram = V' * parentCurlCurl * V;
expectedPortRHS = V' * ports;
verifyLessThan(testCase, norm(basis.mass_gram - expectedMassGram, "fro"), 1e-10);
verifyLessThan(testCase, norm(basis.curlcurl_gram - expectedCurlCurlGram, "fro"), 1e-10);
verifyLessThan(testCase, norm(basis.port_rhs - expectedPortRHS, "fro"), 1e-12);
verifyLessThan(testCase, norm(model.resistance - 3.0 * basis.curlcurl_gram, "fro"), ...
    1e-12 * max(1, norm(model.resistance, "fro")));
verifyLessThan(testCase, norm(model.inductance - 2.5 * basis.mass_gram, "fro"), ...
    1e-12 * max(1, norm(model.inductance, "fro")));

% The Foster modes diagonalise the reduced pair and reproduce its solve.
W = model.modes;
n = model.state_order;
verifyLessThan(testCase, norm(W' * model.inductance * W - eye(n), "fro"), 1e-9);
verifyLessThan(testCase, norm(W' * model.resistance * W - diag(model.decay_rates), "fro"), ...
    1e-9 * max(1, max(model.decay_rates)));
s = 1i * 2 * pi * 50;
direct = (model.resistance + s * model.inductance) \ (-s * basis.port_rhs * [1; 2]);
z = radia.simulink.solveHCurlEddyFosterHarmonic(model, 50, [1; 2]);
verifyLessThan(testCase, norm(W * z - direct) / norm(direct), 1e-9);
verifyTrue(testCase, model.passive);
verifyTrue(testCase, all(isfinite(model.Ad), "all"));
verifyTrue(testCase, all(isfinite(model.Bd), "all"));
end

function testTetHCurlReducedGram(testCase)
requireMexCommands(testCase, "hcurl.tet_reduced_gram");
% Guards: Tet H Curl Reduced Gram.
cellVerts = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1];
exponents = [0, 0, 0];
coefficients = [1, 0, 0];
refPoints = [0.25, 0.25, 0.25];
refWeights = 1;

gram = radia.tetHCurlReducedGram(cellVerts, exponents, coefficients, ...
    1, refPoints, refWeights);
canonicalGram = radia.hcurl.tet_reduced_gram(cellVerts, exponents, ...
    coefficients, 1, refPoints, refWeights);
verifySize(testCase, gram, [1, 1]);
verifyEqual(testCase, canonicalGram, gram, "AbsTol", 1e-14);
verifyTrue(testCase, isfinite(gram));
verifyGreaterThan(testCase, gram, 0);
end

function destroyIHHandle(command, handle)
try
    if handle ~= 0
        radia.internal.callMex(command, handle);
    end
catch
end
end

function testExtendedLegacyObjectsAndFields(testCase)
requireMexCommands(testCase, "radia.ObjBckg");
% Guards: Extended Legacy Objects And Fields.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
% A repeated "off" call can leave the saved global perturbation at zero.
% Restore the documented defaults before integrating through a symmetry line.
radia.FldLenTol(1e-9, 1e-11, 1e-9);
radia.FldLenRndSw("on");

polygonObject = radia.ObjThckPgn(0, 0.2, [0, 0; 1, 0; 0, 1], "x", [0, 0, 1]);
cylinder = radia.ObjCylMag([0, 0, 0], 0.2, 0.4, 8, "z", [0, 0, 1]);
rectangularCurrent = radia.ObjRecCur([0, 0, 0], [0.4, 0.4, 0.1], [0, 0, 1]);
arcCurrent = radia.ObjArcCur([0, 0, 0], [0.2, 0.3], [0, pi / 2], ...
    0.1, 8, "m", "z", 1e5);
raceTrack = radia.ObjRaceTrk([0, 0, 0], [0.2, 0.3], [0.5, 0.5], ...
    0.1, 8, "m", "z", 1e5);
filament = radia.ObjFlmCur([0, 0, 0; 1, 0, 0; 1, 1, 0], 1);
arcPolygonMagnet = radia.ObjArcPgnMag([0, 0], "z", ...
    [0.1, 0; 0.2, 0; 0.2, 0.2; 0.1, 0.2], [0, pi / 4], 4, "nosym", [0, 0, 1]);
background = radia.ObjBckg([0, 0, 1]);

handles = [polygonObject, cylinder, rectangularCurrent, arcCurrent, raceTrack, ...
    filament, arcPolygonMagnet, background];
verifyTrue(testCase, all(handles > 0));
verifyGreaterThan(testCase, radia.ObjGeoVol(polygonObject), 0);
verifyGreaterThan(testCase, radia.ObjGeoVol(cylinder), 0);
verifyGreaterThan(testCase, radia.ObjGeoVol(arcPolygonMagnet), 0);
verifyEqual(testCase, exist("radia.ObjMltExtPgn", "file"), 0);
verifyEqual(testCase, exist("radia.ObjMltExtRtg", "file"), 0);
verifyEqual(testCase, exist("radia.ObjMltExtTri", "file"), 0);

shape = radia.FldFrcShpRtg([0, 0, 1], [1, 1]);
force = radia.FldFrc(cylinder, shape);
verifySize(testCase, force, [1, 3]);
verifyTrue(testCase, all(isfinite(force)));

points = radia.FldLst(cylinder, "b", [-1, 0, 0], [1, 0, 0], 5);
pointsWithArg = radia.FldLst(cylinder, "bz", [-1, 0, 0], [1, 0, 0], 5, "arg", 10);
verifySize(testCase, points, [5, 3]);
verifySize(testCase, pointsWithArg, [5, 2]);
verifyTrue(testCase, all(isfinite([points, pointsWithArg]), "all"));

integral = radia.FldInt(cylinder, "fin", "ibz", [-1, 0, 0], [1, 0, 0]);
centerField = radia.ObjCenFld(cylinder, "B");
verifyTrue(testCase, isscalar(integral) && isfinite(integral));
verifySize(testCase, centerField.center, [1, 3]);
verifySize(testCase, centerField.field, [1, 3]);
verifyTrue(testCase, all(isfinite([centerField.center, centerField.field])));

radia.FldCmpCrt(1e-8, 1e-8, 1e-8, 1e-8, 1e-8, 1e-8);
radia.FldCmpPrc("PrcB->1e-8");
radia.FldLenTol(1e-12, 1e-11, 1e-12);
radia.FldLenRndSw("off");
radia.FldLenRndSw("on");
clear cleanup
end

function testExtendedMaterialsAndNonlinearSolve(testCase)
% Guards: Extended Materials And Nonlinear Solve.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());

isoFormula = radia.MatSatIsoFrm([0.01, 1e5; 0.1, 2e5; 0, 0]);
anisotropic = radia.MatSatAniso(1e-3, [0.01, 1e5, 0.01, 5e4, 0.01, 2e4, 1e-3]);
laminatedTable = radia.MatSatLamTab( ...
    [0, 0; 0.1, 1e4; 0.5, 5e4; 1, 1e5], 0.95, [0, 0, 1]);
laminatedFormula = radia.MatSatLamFrm([0.01, 1e5], [0, 0], [0, 0], ...
    0.95, [0, 0, 1]);
verifyTrue(testCase, all([isoFormula, anisotropic, laminatedTable, laminatedFormula] > 0));

mz = radia.MatMvsH(isoFormula, "mz", [0, 0, 0.1]);
verifyTrue(testCase, isscalar(mz) && isfinite(mz));

vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
object = radia.ObjTetrahedron(vertices, [0, 0, 1]);
radia.MatApl(object, isoFormula);
verifyError(testCase, @() radia.SolveNonl(object, 1e-4, 10, 0, 0), ...
    "radia:mex:Exception");
stats = radia.solveStats();
verifyTrue(testCase, isfield(stats, "t_matrix_build"));
verifyTrue(testCase, isempty(stats.t_matrix_build));
clear cleanup
end

function testHysteresisMaterialsAndState(testCase)
requireMexCommands(testCase, "radia.MatPlayHysteresis");
% Guards: Hysteresis Materials And State.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
tables = {{[0, 1, 2], [0, 1, 2]}};

play = radia.MatPlayHysteresis(1, 0.1, tables);
energy = radia.MatEnergyHysteresis(1, 0.1, tables);
verifyTrue(testCase, all([play, energy] > 0));

magnetization = radia.MatMvsH(play, "m", [100, 0, 0]);
verifySize(testCase, magnetization, [1, 3]);
verifyTrue(testCase, all(isfinite(magnetization)));
state = radia.MatHysSaveState(play);
verifySize(testCase, state, [16, 1]);
nuRev = radia.MatHysGetNuRev(play);
hIrr = radia.MatHysIrreversible(play, [0.1, 0, 0]);
verifyTrue(testCase, isfinite(nuRev));
verifySize(testCase, hIrr, [1, 3]);
verifyTrue(testCase, all(isfinite(hIrr)));
batchB = [0.1, 0, 0; 0.2, 0.01, 0];
batchStates = repmat(state.', size(batchB, 1), 1);
batchH = radia.MatHysForwardBatch(play, batchB, batchStates);
batchStatesOut = radia.MatHysCommitBatch(play, batchB, batchStates);
verifySize(testCase, batchH, [2, 3]);
verifySize(testCase, batchStatesOut, size(batchStates));
verifyTrue(testCase, all(isfinite([batchH, batchStatesOut]), "all"));
radia.MatHysCommitState(play);
radia.MatHysRestoreState(play, state);
clear cleanup
end

function testClosedFormCuboidAverages(testCase)
requireMexCommands(testCase, "radia.AverageDemagTensor");
% Guards: Closed Form Cuboid Averages.
M = [0, 0, 1e5];
sourceMin = [0, 0, 0];
sourceMax = [1, 1, 1];
targetMin = [2, 0, 0];
targetMax = [3, 1, 1];
A = radia.averageDemagTensor(sourceMin, sourceMax, targetMin, targetMax);
B = radia.averageBInBox(M, sourceMin, sourceMax, targetMin, targetMax);
verifySize(testCase, A, [3, 3]);
verifySize(testCase, B, [1, 3]);
verifyTrue(testCase, all(isfinite([A(:); B(:)])));
end

function testAbeElementFillPlanNative(testCase)
requireMexCommands(testCase, "topopt.abe_element_fill_plan");
% Guards: Abe Element Fill Plan Native.
response = [1,1; 1,-1];
result = radia.topopt.solveAbeElementFillPlan( ...
    response,[0.75;1.25],[false;true],[2;3], ...
    FieldResponse=[2,3],ResidualRms=1e-11,Method="dense");
verifyEqual(testCase,result.fill_step,[1;-0.25],"AbsTol",2e-10);
verifyEqual(testCase,result.absolute_fill,[1;-0.25],"AbsTol",2e-10);
verifyEqual(testCase,result.delivered_specification, ...
    [0.75;1.25],"AbsTol",3e-10);
verifyEqual(testCase,result.implied_field_difference,1.25,"AbsTol",3e-10);
verifyEqual(testCase,result.gross_material_volume,2.75,"AbsTol",1e-9);
verifyEqual(testCase,result.net_material_volume,1.25,"AbsTol",1e-9);
verifyEqual(testCase,result.numerical_rank,2);
verifyTrue(testCase,result.converged);
acaResult = radia.topopt.solveAbeElementFillPlan( ...
    [1,1;1,1],[0.75;0.75],[false;true],[2;3], ...
    ResidualRms=1e-11, ...
    Method="aca_qr_tsvd",AcaTolerance=1e-12);
verifyEqual(testCase,acaResult.fill_step,[0.75;0],"AbsTol",3e-10);
verifyTrue(testCase,acaResult.converged);

rows = [1,2,3,4; 4,3,2,1];
elementResponse = radia.topopt.contractHDivElementFillResponse( ...
    rows,{[1,2],[3,4]},[1;2],{[2;-1],[0.5;2]});
jacobian = [1,2; -1,0.5; 3,-2];
composed = radia.topopt.composeSpecificationFillResponse( ...
    jacobian,elementResponse,[1;3]);
verifyEqual(testCase,composed,jacobian([1,3],:)*elementResponse, ...
    "AbsTol",2e-14);

height = radia.topopt.binElementFillToInterfaceHeight( ...
    [0.5;-0.25],[2;4],[0.5;1.5],[0.5;0.5], ...
    [0;1;2],[0;1],[2;4]);
verifyEqual(testCase,height.signed_volume,[1;-1],"AbsTol",2e-14);
verifyEqual(testCase,height.height_change,[-0.5;0.25],"AbsTol",2e-14);
displacement = radia.topopt.blendedInterfaceDisplacement( ...
    [0,0.5,1,2,3,4],1,0,3,2);
verifyEqual(testCase,displacement,[0,1,2,1,0,0],"AbsTol",2e-14);
end
