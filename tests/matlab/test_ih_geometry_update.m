function tests = test_ih_geometry_update
%TEST_IH_GEOMETRY_UPDATE Geometry watch/rebuild block and engine.
%   Mechanics under test: content-fingerprint staleness detection, the
%   assemble command running exactly when needed, configuration reload
%   into the model workspace, crossed .vol/.step repair, and the
%   fail-loud paths (stale with auto off, two STEP inputs).
tests = functiontests(localfunctions);
end


function testPanelZsProvenanceChecksSnapshotAndClearedInput(testCase)
work = string(tempname("C:\temp")); mkdir(work);
cleanup = onCleanup(@() rmdir(work, "s")); %#ok<NASGU>
file = fullfile(work, "config.json");
source = fullfile(work, "zs.json");
config.surface_impedance = struct("mode","specified-panel", ...
    "file_sha256","snapshot-hash","source_file",source);
writelines(jsonencode(config), file);
radia.simulink.verifyIHPanelImpedanceProvenance(file,source,"snapshot-hash");
verifyError(testCase, @() radia.simulink.verifyIHPanelImpedanceProvenance(file,source,"different-hash"), ...
    "radia:simulink:IHPanelZsProvenance");
verifyError(testCase, @() radia.simulink.verifyIHPanelImpedanceProvenance(file,"",""), ...
    "radia:simulink:IHPanelZsProvenance");
config.surface_impedance.mode = "uniform-linear";
writelines(jsonencode(config), file);
radia.simulink.verifyIHPanelImpedanceProvenance(file,"","");
end

function testPanelZsPathSpellingsShareTheResolvedProvenance(testCase)
work = string(tempname("C:\temp")); mkdir(work); mkdir(fullfile(work, "sub"));
cleanup = onCleanup(@() rmdir(work, "s")); %#ok<NASGU>
source = fullfile(work, "zs.json");
writelines("{}", source);
resolved = string(java.io.File(char(source)).getCanonicalPath());
spellings = [replace(source, "\", "/"), fullfile(work, "sub", "..", "zs.json")];
file = fullfile(work, "config.json");
config.surface_impedance = struct("mode","specified-panel", ...
    "file_sha256","snapshot-hash","source_file",resolved);
writelines(jsonencode(config), file);
for spelling = spellings
    canonical = radia.simulink.canonicalInputPath(spelling);
    verifyEqual(testCase, canonical, resolved);
    radia.simulink.verifyIHPanelImpedanceProvenance(file, canonical, "snapshot-hash");
end
verifyError(testCase, @() radia.simulink.canonicalInputPath("relative.json"), "radia:simulink:IHInputPath");
end
