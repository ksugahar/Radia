function tests = test_radia_mex
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
setupRadiaMexTest(testCase, false);
end

function testApi(testCase)
% Guards: checked handle count and the configured native CPU thread cap.
api = radia.apiInfo();
threads = getenv("RADIA_NUM_THREADS");
if isempty(threads)
    expected = 1;
else
    expected = str2double(threads);
end
verifyEqual(testCase, api.shared_cpu_threads, expected);
verifyGreaterThanOrEqual(testCase, api.handle_count, 0);
end

function testContainerBorrowsMembersAfterOriginalTokenIsDeleted(testCase)
% Guards: Container Borrows Members After Original Token Is Deleted.
before = radia.apiInfo().handle_count;
object = radia.ObjRecCur([0 0 0], [1 2 3], [0 0 1]);
container = radia.ObjCnt(object);
radia.UtiDel(object);
verifyEqual(testCase, radia.ObjCntSize(container), 1);
borrowed = radia.ObjCntStuf(container);
again = radia.ObjCntStuf(container);
verifyClass(testCase, borrowed, "uint64");
verifyNotEqual(testCase, borrowed, again);
verifyNotEqual(testCase, borrowed, object);
oracle = matlabMexOracle();
verifyTrue(testCase, isequal(radia.ObjGeoVol(borrowed), double(oracle.rectangular_current_volume(int32(0)))));
radia.ObjScaleCur(borrowed, 2);
field = radia.RadiaField(borrowed, "b");
verifyEqual(testCase, field.fieldInfo().radia_obj, borrowed);
verifyError(testCase, @() radia.UtiDel(borrowed), "radia:mex:Exception");
delete(field);
radia.UtiDel(borrowed);
radia.UtiDel(again);
verifyEqual(testCase, radia.ObjCntSize(container), 1);
radia.UtiDel(container);
verifyEqual(testCase, radia.apiInfo().handle_count, before);
end

function testDuplicateRetainsGeometryAfterDeletingSource(testCase)
% Guards: Duplicate Retains Geometry After Deleting Source.
object = radia.ObjRecCur([0 0 0], [1 2 3], [0 0 1]);
copy = radia.ObjDpl(object);
radia.UtiDel(object);
cleanup = onCleanup(@() radia.UtiDel(copy));
verifyClass(testCase, copy, "uint64");
verifyNotEqual(testCase, copy, object);
oracle = matlabMexOracle();
verifyTrue(testCase, isequal(radia.ObjGeoVol(copy), double(oracle.rectangular_current_volume(int32(0)))));
end

function testContainerRejectsCyclesBeforeAddingAnyObjects(testCase)
% Guards: Container Rejects Cycles Before Adding Any Objects.
object = radia.ObjRecCur([0 0 0], [1 2 3], [0 0 1]);
child = radia.ObjCnt([]);
parent = radia.ObjCnt(child);
alias = radia.ObjCntStuf(parent);
cleanup = onCleanup(@() deleteContainerFixture(alias, parent, child, object));

verifyError(testCase, @() radia.ObjAddToCnt(child, [object, alias]), "radia:mex:Exception");
verifyEqual(testCase, radia.ObjCntSize(child), 0);
verifyError(testCase, @() radia.ObjAddToCnt(child, parent), "radia:mex:Exception");
verifyEqual(testCase, radia.ObjCntSize(child), 0);
radia.ObjAddToCnt(child, object);
verifyEqual(testCase, radia.ObjCntSize(child), 1);
oracle = matlabMexOracle();
verifyTrue(testCase, isequal(radia.ObjGeoVol(parent), double(oracle.rectangular_current_volume(int32(2)))));
end

function deleteContainerFixture(alias, parent, child, object)
radia.UtiDel(alias);
radia.UtiDel(parent);
radia.UtiDel(child);
radia.UtiDel(object);
end

function testRectangularCurrentSourceProtectsDependentHandles(testCase)
% Guards: Rectangular Current Source Protects Dependent Handles.
before = radia.apiInfo().handle_count;
object = radia.ObjRecCur([0 0 0], [1 2 3], [0 0 1]);
verifyClass(testCase, object, "uint64");
field = radia.RadiaField(object, "b");
verifyEqual(testCase, field.fieldInfo().radia_obj, object);
verifyError(testCase, @() radia.UtiDel(object), "radia:mex:Exception");
verifyError(testCase, @() radia.UtiDelAll(), "radia:mex:Exception");
delete(field);
radia.UtiDel(object);
verifyError(testCase, @() radia.UtiDel(object), "radia:mex:Exception");
verifyEqual(testCase, radia.apiInfo().handle_count, before);
end

function testRectangularMaxwellForceMatchesPython(testCase)
% Guards: force shape handles, native force parity, and deleted-handle rejection.
center = [0, 0, 0];
dimensions = [0.1, 0.08, 0.04];
currentDensity = [1e6, 0, 0];
surfaceCenter = [0, 0, 0.08];
surfaceSize = [0.06, 0.04];
source = radia.ObjRecCur(center, dimensions, currentDensity);
deleteSource = onCleanup(@() radia.UtiDel(source));
shape = radia.FldFrcShpRtg(surfaceCenter, surfaceSize);
deleteShape = onCleanup(@() radia.UtiDel(shape));

reference = py.importlib.import_module("radia._radia_pybind");
refSource = reference.ObjRecCur(py.numpy.asarray(center), ...
    py.numpy.asarray(dimensions), py.numpy.asarray(currentDensity));
deleteRefSource = onCleanup(@() reference.UtiDel(refSource));
refShape = reference.FldFrcShpRtg(py.numpy.asarray(surfaceCenter), py.numpy.asarray(surfaceSize));
deleteRefShape = onCleanup(@() reference.UtiDel(refShape));
expected = reshape(double(reference.FldFrc(refSource, refShape)), 1, 3);
actual = radia.FldFrc(source, shape);
verifySize(testCase, actual, [1, 3]);
verifyGreaterThan(testCase, norm(expected), 0);
verifyLessThanOrEqual(testCase, norm(actual - expected), 1e-6 * norm(expected));

clear deleteShape
verifyError(testCase, @() radia.FldFrc(source, shape), "radia:mex:Exception");
clear deleteSource deleteRefShape deleteRefSource
end

function testRadiaCoreVersionMatchesPython(testCase)
% Guards: Radia Core Version Matches Python.
reference = py.importlib.import_module("radia._radia_pybind");
verifyEqual(testCase, radia.UtiVer(), double(reference.UtiVer()));
end

function testLegacyTetraFieldRoute(testCase)
% Guards: Legacy Tetra Field Route.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
object = radia.ObjTetrahedron(vertices, [0, 0, 1]);
container = radia.ObjCnt(object);

verifyEqual(testCase, radia.ObjGeoVol(object), 1 / 6, "AbsTol", 1e-14);
verifyGreaterThanOrEqual(testCase, radia.ObjDegFre(container), 0);

points = [2, 2, 2; 3, 2, 1];
B = radia.Fld(container, "b", points);
H = radia.Fld(container, "h", points);
A = radia.Fld(container, "a", points);
phi = radia.Fld(container, "phi", points);
verifySize(testCase, B, [2, 3]);
verifySize(testCase, H, [2, 3]);
verifySize(testCase, A, [2, 3]);
verifySize(testCase, phi, [2, 1]);
verifyTrue(testCase, all(isfinite([B, H, A, phi]), "all"));
verifyGreaterThan(testCase, norm(B, "fro"), 0);
clear cleanup
end

function testTetrahedronCurrentSource(testCase)
% Guards: tetrahedral current construction and the shared native field result.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
object = radia.ObjTetrahedronCurrent(vertices, [0, 0, 1e6]);

verifyEqual(testCase, radia.ObjGeoVol(object), 1 / 6, "AbsTol", 1e-14);
B = radia.Fld(object, "b", [2, 2, 2]);
verifySize(testCase, B, [1, 3]);
verifyTrue(testCase, all(isfinite(B)));
verifyGreaterThan(testCase, norm(B), 0);
reference = py.importlib.import_module("radia._radia_pybind");
pyVertices = py.numpy.asarray(vertices);
refObject = reference.ObjTetrahedronCurrent(pyVertices.tolist(), py.numpy.asarray([0, 0, 1e6]));
deleteReference = onCleanup(@() reference.UtiDel(refObject));
expected = reshape(double(py.numpy.asarray(reference.Field(refObject, "b", ...
    py.numpy.asarray([2, 2, 2])))), 1, 3);
verifyEqual(testCase, B, expected);
clear deleteReference
clear cleanup
end

function testLineFieldAndIntegralMatchPython(testCase)
% Guards: native line-result dimensions, distance column and integral parity.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
center = [0.1, 0.2, 0.3];
magnetization = [0, 0, 1e5];
object = radia.ObjCylMag(center, 0.2, 0.4, 8, "z", magnetization);
refObject = reference.ObjCylMag(py.numpy.asarray(center), 0.2, 0.4, int32(8), ...
    "z", py.numpy.asarray(magnetization));
deleteReference = onCleanup(@() reference.UtiDel(refObject));
first = [0.8, 0.9, 1.0];
last = [1.2, 1.3, 1.4];
pyFirst = py.list(num2cell(first));
pyLast = py.list(num2cell(last));
for selector = ["b", "bz"]
    for mode = ["arg", "noarg"]
        actual = radia.FldLst(object, selector, first, last, 5, mode, 2);
        expected = double(py.numpy.asarray(reference.FldLst( ...
            refObject, selector, pyFirst, pyLast, int32(5), mode, 2)));
        verifyEqual(testCase, actual, reshape(expected, size(actual)));
    end
end
expected = double(reference.FldInt(refObject, "fin", "ibz", pyFirst, pyLast));
verifyEqual(testCase, radia.FldInt(object, "fin", "ibz", first, last), expected);
% Core expands the legacy one-point request to 101. Python allocates one row.
verifySize(testCase, radia.FldLst(object, "bz", first, last, 1), [101, 1]);
clear deleteReference cleanup
end

function testMagneticMaterialsMatchPython(testCase)
% Guards: material input layout, material attachment and M(H) parity.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
axis = [0, 0, 1];
pyAxis = py.numpy.asarray(axis);
formula = [0.01, 1e5; 0.1, 2e5; 0, 0];
pyFormula = py.numpy.asarray(formula);
bh = [0, 0; 100, 0.1; 1000, 0.5; 1e5, 1];
mh = [0, 0; 100, 1e4; 1000, 5e4; 1e5, 1e5];
pyBh = py.numpy.asarray(bh);
pyMh = py.numpy.asarray(mh);
per = [0.01, 1e5, 0.01, 5e4, 0.01, 2e4, 1e-3];
% The Python binding counts nested rows but flattens their contents.
% Encode the same seven native coefficients in the leading entries.
pyPer = py.numpy.asarray(reshape([per, zeros(1, 7)], 2, []).');
material = [radia.MatLin(20), radia.MatLin([20, 10], axis), ...
    radia.MatPM(1.2, 9e5, axis), radia.MatSatIsoFrm(formula), ...
    radia.MatSatIsoTab(bh), radia.MatSatLamTab(mh, 0.95, axis), ...
    radia.MatSatLamFrm(formula(1, :), formula(2, :), formula(3, :), 0.95, axis), ...
    radia.MatSatAniso(1e-3, per)];
refMaterial = {reference.MatLin(20.0), reference.MatLin(py.list({20.0, 10.0}), py.list({0, 0, 1})), ...
    reference.MatPM(1.2, 9e5, pyAxis), reference.MatSatIsoFrm(pyFormula.tolist()), ...
    reference.MatSatIsoTab(pyBh.tolist()), reference.MatSatLamTab(pyMh.tolist(), 0.95, pyAxis), ...
    reference.MatSatLamFrm(py.list(num2cell(formula(1, :))), py.list(num2cell(formula(2, :))), ...
        py.list(num2cell(formula(3, :))), 0.95, py.list({0, 0, 1})), ...
    reference.MatSatAniso(py.list({py.list({1e-3, 0.0})}), pyPer.tolist())};
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
pyVertices = py.numpy.asarray(vertices);
field = [11, 22, 33];
pyField = py.numpy.asarray(field);
for index = 1:numel(material)
    refMat = refMaterial{index};
    deleteMaterial = onCleanup(@() reference.UtiDel(refMat));
    object = radia.ObjTetrahedron(vertices, axis);
    refObject = reference.ObjTetrahedron(pyVertices.tolist(), pyAxis);
    deleteObject = onCleanup(@() reference.UtiDel(refObject));
    verifyEqual(testCase, radia.MatApl(object, material(index)), object);
    reference.MatApl(refObject, refMat);
    expected = reshape(double(reference.MatMvsH(refObject, "m", pyField)), 1, 3);
    verifyEqual(testCase, radia.MatMvsH(object, "m", field), expected);
    clear deleteObject deleteMaterial
end
verifyError(testCase, @() radia.MatMvsH(material(1), "mm", field), "radia:mex:Exception");
clear cleanup
end

function testStandardPolyhedraMatchPython(testCase)
% Guards: ordered face connectivity, volumes, and same-kernel external fields.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
hex = [0, 0, 0; 1, 0, 0; 1, 1, 0; 0, 1, 0; ...
       0, 0, 1; 1, 0, 1; 1, 1, 1; 0, 1, 1];
wedge = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1; 1, 0, 1; 0, 1, 1];
pyramid = [hex(1:4, :); 0.5, 0.5, 1];
coordinates = {hex, wedge, pyramid};
constructors = {@radia.ObjHexahedron, @radia.ObjWedge, @radia.ObjPyramid};
pyConstructors = {py.getattr(reference, "ObjHexahedron"), ...
    py.getattr(reference, "ObjWedge"), py.getattr(reference, "ObjPyramid")};
magnetization = [0.1, 0.2, 0.3];
pyMagnetization = py.numpy.asarray(magnetization);
point = [1.8, 1.9, 2.2];
pyPoint = py.numpy.asarray(point);
for index = 1:3
    vertices = coordinates{index};
    create = constructors{index};
    object = create(vertices, magnetization);
    pyVertices = py.numpy.asarray(vertices);
    refCreate = pyConstructors{index};
    refObject = refCreate(pyVertices.tolist(), pyMagnetization);
    deleteReference = onCleanup(@() reference.UtiDel(refObject));
    verifyEqual(testCase, radia.ObjGeoVol(object), double(reference.ObjGeoVol(refObject)));
    expected = reshape(double(py.numpy.asarray(reference.Field(refObject, "b", pyPoint))), 1, 3);
    verifyEqual(testCase, radia.Fld(object, "b", point), expected);
    clear deleteReference
end
clear cleanup
end

function testCheckedTransformsMatchPython(testCase)
% Guards: left and right composition order and stable in-place handles.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
magnetization = [0.1, 0.2, 0.3];
offset = [0.25, 0.5, 0.75];
origin = [0, 0, 0];
axis = [0, 0, 1];
rotation = radia.TrfRot(origin, axis, pi / 3);
inversion = radia.TrfInv();
refRotation = reference.TrfRot(py.numpy.asarray(origin), py.numpy.asarray(axis), pi / 3);
deleteRotation = onCleanup(@() reference.UtiDel(refRotation));
refInversion = reference.TrfInv();
deleteInversion = onCleanup(@() reference.UtiDel(refInversion));
pyVertices = py.numpy.asarray(vertices);
for side = ["left", "right"]
    object = radia.ObjTetrahedron(vertices, magnetization);
    refObject = reference.ObjTetrahedron(pyVertices.tolist(), py.numpy.asarray(magnetization));
    deleteObject = onCleanup(@() reference.UtiDel(refObject));
    translation = radia.TrfTrsl(offset);
    refTranslation = reference.TrfTrsl(py.numpy.asarray(offset));
    deleteTranslation = onCleanup(@() reference.UtiDel(refTranslation));
    if side == "left"
        composed = radia.TrfCmbL(translation, rotation);
        reference.TrfCmbL(refTranslation, refRotation);
    else
        composed = radia.TrfCmbR(translation, rotation);
        reference.TrfCmbR(refTranslation, refRotation);
    end
    verifyEqual(testCase, composed, translation);
    verifyEqual(testCase, radia.TrfOrnt(object, composed), object);
    verifyEqual(testCase, radia.TrfOrnt(object, inversion), object);
    reference.TrfOrnt(refObject, refTranslation);
    reference.TrfOrnt(refObject, refInversion);
    actual = radia.ObjM(object);
    expected = reference.ObjM(refObject);
    verifyEqual(testCase, actual.center, double(py.numpy.asarray(expected{"center"})), "AbsTol", 1e-14);
    verifyEqual(testCase, actual.magnetization, ...
        double(py.numpy.asarray(expected{"magnetization"})), "AbsTol", 1e-14);
    clear deleteObject deleteTranslation
end
clear deleteRotation deleteInversion cleanup
end

function testCurvedMagnetsAndCurrentsMatchPython(testCase)
% Guards: annular construction, current coil geometry, and axis-edge rejection.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
profile = [0.2, 0; 0.3, 0; 0.3, 0.1; 0.2, 0.1];
angles = [0, pi / 4];
magnetization = [0, 0, 1e5];
magnet = radia.ObjArcPgnMag([0, 0], "z", profile, angles, 4, "nosym", magnetization);
pyProfile = py.numpy.asarray(profile);
refMagnet = reference.ObjArcPgnMag(py.list({0.0, 0.0}), "z", pyProfile.tolist(), ...
    py.list(num2cell(angles)), int32(4), "nosym", py.list(num2cell(magnetization)));
deleteMagnet = onCleanup(@() reference.UtiDel(refMagnet));
center = [0.1, 0.2, 0.3];
radii = [0.2, 0.3];
lengths = [0.4, 0.5];
height = 0.1;
j = 1e5;
arc = radia.ObjArcCur(center, radii, angles, height, 8, "m", "z", j);
track = radia.ObjRaceTrk(center, radii, lengths, height, 8, "m", "z", j);
pyCenter = py.numpy.asarray(center);
pyRadii = py.numpy.asarray(radii);
refArc = reference.ObjArcCur(pyCenter, pyRadii, py.numpy.asarray(angles), height, int32(8), "m", "z", j);
deleteArc = onCleanup(@() reference.UtiDel(refArc));
refTrack = reference.ObjRaceTrk(pyCenter, pyRadii, py.numpy.asarray(lengths), height, int32(8), "m", "z", j);
deleteTrack = onCleanup(@() reference.UtiDel(refTrack));
point = [0.8, 0.9, 1.2];
pyPoint = py.numpy.asarray(point);
tokens = [magnet, arc, track];
references = {refMagnet, refArc, refTrack};
for index = 1:3
    refToken = references{index};
    verifyEqual(testCase, radia.ObjGeoVol(tokens(index)), double(reference.ObjGeoVol(refToken)));
    expected = reshape(double(py.numpy.asarray(reference.Field(refToken, "b", pyPoint))), 1, 3);
    verifyEqual(testCase, radia.Fld(tokens(index), "b", point), expected);
end

% The closing edge is on the axis. This call must fail before core entry.
axisProfile = [0, 0; 0.3, 0; 0.3, 0.1; 0, 0.1];
try
    unsafeMagnet = radia.ObjArcPgnMag([0, 0], "z", axisProfile, angles, 4, "nosym", magnetization);
    %#ok<NASGU>
    verifyFail(testCase, "An axis-aligned edge must be rejected.");
catch exception
    verifyEqual(testCase, string(exception.identifier), "radia:mex:Exception");
    verifyTrue(testCase, contains(exception.message, "edge 4-1"));
    verifyTrue(testCase, contains(exception.message, "SetArcPolygon"));
end
clear deleteTrack deleteArc deleteMagnet cleanup
end

function testExtrudedAndCylindricalMagnetsMatchPython(testCase)
% Guards: polygon layout, axis convention, volume, and field parity.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
polygon = [0, 0; 0.4, 0; 0, 0.3];
magnetization = [0.2, -0.1, 1e5];
pyPolygon = py.numpy.asarray(polygon);
pyMagnetization = py.numpy.asarray(magnetization);
extrusion = radia.ObjThckPgn(0.1, 0.2, polygon, "x", magnetization);
refExtrusion = reference.ObjThckPgn(0.1, 0.2, pyPolygon.tolist(), "x", pyMagnetization);
deleteExtrusion = onCleanup(@() reference.UtiDel(refExtrusion));
center = [0.3, 0.2, 0.1];
cylinder = radia.ObjCylMag(center, 0.2, 0.4, 8, "z", magnetization);
refCylinder = reference.ObjCylMag(py.numpy.asarray(center), 0.2, 0.4, int32(8), "z", pyMagnetization);
deleteCylinder = onCleanup(@() reference.UtiDel(refCylinder));
point = [0.8, 0.9, 1.2];
pyPoint = py.numpy.asarray(point);
verifyEqual(testCase, radia.ObjGeoVol(extrusion), double(reference.ObjGeoVol(refExtrusion)));
verifyEqual(testCase, radia.ObjGeoVol(cylinder), double(reference.ObjGeoVol(refCylinder)));
verifyEqual(testCase, radia.Fld(extrusion, "b", point), ...
    reshape(double(py.numpy.asarray(reference.Field(refExtrusion, "b", pyPoint))), 1, 3));
verifyEqual(testCase, radia.Fld(cylinder, "b", point), ...
    reshape(double(py.numpy.asarray(reference.Field(refCylinder, "b", pyPoint))), 1, 3));
verifyError(testCase, @() radia.ObjCylMag(center, 0.2, 0.4, 8, "q", magnetization), ...
    "radia:mex:Exception");
clear deleteCylinder deleteExtrusion cleanup
end

function testGroupedObjectMagnetizationMatchesIndividualPythonObjects(testCase)
% Guards: size-checked output for two fixed magnets with zero material DOFs.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
reference = py.importlib.import_module("radia._radia_pybind");
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
magnetizations = [0.1, 0.2, 0.3; -0.5, 0.25, 0.1];
tokens = zeros(1, 2, "uint64");
expectedCenters = zeros(2, 3);
expectedMagnetizations = zeros(2, 3);
for index = 1:2
    points = vertices + [2 * (index - 1), 0, 0];
    values = magnetizations(index, :);
    tokens(index) = radia.ObjTetrahedron(points, values);
    pyPoints = py.numpy.asarray(points);
    refObject = reference.ObjTetrahedron(pyPoints.tolist(), py.numpy.asarray(values));
    deleteReference = onCleanup(@() reference.UtiDel(refObject));
    member = reference.ObjM(refObject);
    expectedCenters(index, :) = double(py.numpy.asarray(member{"center"}));
    expectedMagnetizations(index, :) = double(py.numpy.asarray(member{"magnetization"}));
    clear deleteReference
end
group = radia.ObjCnt(tokens);
verifyEqual(testCase, radia.ObjDegFre(group), 0);
state = radia.ObjM(group);
verifyEqual(testCase, state.center, expectedCenters, "AbsTol", 1e-14);
verifyEqual(testCase, state.magnetization, expectedMagnetizations, "AbsTol", 1e-14);
clear cleanup
end

function testLegacyObjectsAndTransforms(testCase)
% Guards: Legacy Objects And Transforms.
radia.UtiDelAll();
cleanup = onCleanup(@() radia.UtiDelAll());
vertices = [0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1];
object = radia.ObjTetrahedron(vertices, [0, 0, 1]);
state = radia.ObjM(object);
verifySize(testCase, state.center, [1, 3]);
verifyEqual(testCase, state.magnetization, [0, 0, 1], "AbsTol", 1e-14);

radia.ObjSetM(object, [0.1, 0.2, 0.3]);
state = radia.ObjM(object);
verifyEqual(testCase, state.magnetization, [0.1, 0.2, 0.3], ...
    "AbsTol", 1e-14);

copy = radia.ObjDpl(object);
container = radia.ObjCnt(object);
radia.ObjAddToCnt(container, copy);
verifyEqual(testCase, radia.ObjCntSize(container), 2);
members = radia.ObjCntStuf(container);
verifyClass(testCase, members, "uint64");
verifyEqual(testCase, numel(members), 2);
for member = members
    radia.UtiDel(member);
end

translation = radia.TrfTrsl([1, 2, 3]);
rotation = radia.TrfRot([0, 0, 0], [0, 0, 1], pi / 3);
inversion = radia.TrfInv();
verifyGreaterThan(testCase, radia.TrfCmbL(translation, rotation), 0);
verifyGreaterThan(testCase, radia.TrfCmbR(rotation, inversion), 0);
moved = radia.TrfOrnt(copy, translation);
verifyEqual(testCase, radia.ObjGeoVol(moved), 1 / 6, "AbsTol", 1e-14);

verifyGreaterThan(testCase, radia.MatPM(1.2, 900000, [0, 0, 1]), 0);
verifyGreaterThan(testCase, radia.UtiVer(), 0);
clear cleanup
end

function testSolverConfigurationParity(testCase)
% Guards: solver options round-trip through the same shared configuration.
original = radia.getSolverConfig();
reference = py.importlib.import_module("radia._radia_pybind");
referenceOriginal = reference.GetSolverConfig();
cleanup = onCleanup(@() restoreSolverConfiguration(original, reference, referenceOriginal));
options = struct( ...
    "relax_param", 0.25, ...
    "newton_method", true, ...
    "newton_damping", true, ...
    "newton_damping_max_iter", 4, ...
    "newton_damping_min_omega", 0.02, ...
    "b_input_newton", false, ...
    "b_input_hantila", true, ...
    "hantila_alpha", 0.3, ...
    "hantila_relax", 0.4, ...
    "keep_magnetization", true);
radia.solverConfig(options);
setPythonSolverConfiguration(reference, options);
changed = radia.getSolverConfig();
expected = reference.GetSolverConfig();
names = fieldnames(options);
for index = 1:numel(names)
    name = names{index};
    if islogical(options.(name))
        verifyEqual(testCase, changed.(name), logical(expected{name}));
    else
        verifyEqual(testCase, changed.(name), double(expected{name}));
    end
end
verifyEqual(testCase, changed.relax_param, 0.25, "AbsTol", 1e-14);
verifyTrue(testCase, changed.newton_method);
verifyTrue(testCase, changed.newton_damping);
verifyEqual(testCase, changed.newton_damping_max_iter, 4);
verifyEqual(testCase, changed.newton_damping_min_omega, 0.02, "AbsTol", 1e-14);
verifyFalse(testCase, changed.b_input_newton);
verifyTrue(testCase, changed.b_input_hantila);
verifyEqual(testCase, changed.hantila_alpha, 0.3, "AbsTol", 1e-14);
verifyEqual(testCase, changed.hantila_relax, 0.4, "AbsTol", 1e-14);
verifyTrue(testCase, changed.keep_magnetization);
verifyError(testCase, @() radia.solverConfig(struct("relax_param", 0.5, "unknown", true)), ...
    "radia:mex:Exception");
verifyEqual(testCase, radia.getSolverConfig(), changed);
clear cleanup
end

function setPythonSolverConfiguration(reference, options)
names = fieldnames(options);
args = cell(1, 2 * numel(names));
for index = 1:numel(names)
    name = names{index};
    value = options.(name);
    if strcmp(name, "newton_damping_max_iter")
        value = int32(value);
    end
    args(2 * index - 1:2 * index) = {name, value};
end
reference.SolverConfig(pyargs(args{:}));
end

function restoreSolverConfiguration(original, reference, referenceOriginal)
% Damping values can be set only while damping is enabled.
radia.solverConfig(struct("newton_damping", true, ...
    "newton_damping_max_iter", original.newton_damping_max_iter, ...
    "newton_damping_min_omega", original.newton_damping_min_omega));
radia.solverConfig(original);
for name = string(fieldnames(original)).'
    key = char(name);
    if islogical(original.(key))
        original.(key) = logical(referenceOriginal{key});
    else
        original.(key) = double(referenceOriginal{key});
    end
end
reference.SolverConfig(pyargs("newton_damping", true, ...
    "newton_damping_max_iter", int32(original.newton_damping_max_iter), ...
    "newton_damping_min_omega", original.newton_damping_min_omega));
setPythonSolverConfiguration(reference, original);
end
