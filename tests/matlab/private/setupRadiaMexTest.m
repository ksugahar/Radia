function setupRadiaMexTest(testCase, needsMesh)
% Prepare the source-tree MATLAB path and an owned mesh fixture when needed.
testDir = fileparts(fileparts(mfilename("fullpath")));
repoRoot = fileparts(fileparts(testDir));
matlabDir = fullfile(repoRoot, "packages", "radia-simulink", "matlab");
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(matlabDir));
radia.setup(ConfigureSimulinkFileGeneration=false);
if needsMesh
    path = writeUnitTetra();
    testCase.TestData.meshPath = path;
    testCase.addTeardown(@delete, path);
end
end

function path = writeUnitTetra()
if ispc && isfolder("C:\temp")
    scratch = "C:\temp";
else
    scratch = string(tempdir);
end
path = string(tempname(scratch)) + ".vol";
lines = [
    "mesh3d"
    "dimension"
    "3"
    "geomtype"
    "0"
    "facedescriptors"
    "1"
    "1 1 0 1 1"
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
file = fopen(path, "w");
if file < 0
    error("radia:test:MeshWrite", "Could not create %s", path);
end
cleanup = onCleanup(@() fclose(file));
fprintf(file, "%s\n", lines);
clear cleanup
end
