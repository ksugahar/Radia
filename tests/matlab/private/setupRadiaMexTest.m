function setupRadiaMexTest(testCase, needsMesh)
% Prepare the source-tree MATLAB path and an owned mesh fixture when needed.
testDir = fileparts(fileparts(mfilename("fullpath")));
repoRoot = fileparts(fileparts(testDir));
matlabDir = fullfile(repoRoot, "packages", "radia-simulink", "matlab");
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(matlabDir));
radia.setup(ConfigureSimulinkFileGeneration=false);
if needsMesh
    path = writeUnitTetra(string(tempdir));
    testCase.TestData.meshPath = path;
    testCase.addTeardown(@delete, path);
    [directory, stem] = fileparts(path);
    report = fullfile(directory, stem + ".vol-check.json");
    copyfile(fullfile(testDir, "private", "unit_tetra.vol-check.json"), report);
    testCase.addTeardown(@delete, report);
end
end

function path = writeUnitTetra(scratch)
path = string(tempname(scratch)) + ".vol";
% Each surface row assigns boundary 1. Let Netgen derive the face descriptor
% from those rows so it does not add an unused, unnamed descriptor.
lines = [
    "mesh3d"
    "dimension"
    "3"
    "geomtype"
    "0"
    "surfaceelements"
    "4"
    "1 1 1 0 3 1 2 3"
    "1 1 1 0 3 1 4 2"
    "1 1 1 0 3 2 4 3"
    "1 1 1 0 3 3 4 1"
    "volumeelements"
    "1"
    "1 4 1 2 3 4"
    "points"
    "4"
    "0 0 0"
    "1 0 0"
    "0 1 0"
    "0 0 1"
    "pointelements"
    "0"
    "materials"
    "1"
    "1 air"
    "bcnames"
    "1"
    "1 outer"
    "endmesh"
    ];
file = fopen(path, "wb");
if file < 0
    error("radia:test:MeshWrite", "Could not create %s", path);
end
cleanup = onCleanup(@() fclose(file));
fprintf(file, "%s\n", lines);
clear cleanup
end
