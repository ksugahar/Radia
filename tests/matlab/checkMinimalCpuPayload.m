function checkMinimalCpuPayload(stage, work)
%CHECKMINIMALCPUPAYLOAD Verify the staged library and both numerical routes.
arguments
    stage (1,1) string {mustBeFolder}
    work (1,1) string {mustBeFolder}
end
savedPath = path;
restorePath = onCleanup(@() path(savedPath));
addpath(stage);
for entry = ["radia.setup","radia.cuboidField","radia.hFromSegmentsComplex", ...
        "radia_fld_sfun","radia_mex"]
    assert(startsWith(string(which(entry)),stage+filesep,IgnoreCase=true), ...
        'radia:stage:Shadowed','%s did not resolve from the stage.',entry);
end
radia.setup(SimulinkFileGenerationRoot=fullfile(work,"filegen"));
assert(isempty(which("radia.gpu.cuboidField")));
assertRejected(@() callMex("biot_savart.h_segments_complex","gpu"),"unavailable");
assertRejected(@() callMex("radia.cuboidField","gpu"),"unavailable");
assertRejected(@() callMex("api.commands","cpu"),"unavailable");
assertRejected(@() callMex("sparsesolv.solve","cpu"),"unavailable");

filament = jsondecode(fileread(fullfile(work,"filament-oracle.json")));
[hRe,hIm] = radia.hFromSegmentsComplex(reshape(filament.segments,[2,2,3]), ...
    reshape(filament.points,[3,3]),filament.real,filament.imag,filament.threads);
assert(isequal(bits(hRe),string(filament.real_bits(:))));
assert(isequal(bits(hIm),string(filament.imag_bits(:))));

library = "radia_simulink_library";
load_system(fullfile(stage,library+".slx"));
libraryCleanup = onCleanup(@() closeOwned(library));
block = library+"/CPU Fld";
contents = string(find_system(library,"SearchDepth",1,"Type","Block"));
assert(isequal(contents,block) && strcmp(get_param(block,"FunctionName"),"radia_fld_sfun"));
assert(~isempty(Simulink.Mask.get(block)));
cases = jsondecode(fileread(fullfile(work,"fld-oracle.json")));
results = struct();
for name = string(fieldnames(cases))'
    results.(name) = checkCase(block,name,cases.(name),work);
end
report = struct("matlab",version,"simulink",ver("simulink"),"routes",results, ...
    "filament_real_bits",bits(hRe),"filament_imag_bits",bits(hIm));
fid = fopen(fullfile(work,"lifecycle.json"),"w","n","UTF-8");
assert(fid >= 0);
closeReport = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report));
end

function result = checkCase(block,name,fixture,work)
expected = string(fixture.bits(:));
assert(isequal(bits(radia.cuboidField(fixture.boxes,fixture.points)),expected));
model = "minimal_cpu_"+name;
new_system(model);
cleanup = onCleanup(@() closeOwned(model));
add_block(block,model+"/Fld","LinkStatus","none", ...
    "Parameters","fldBoxes,fldPoints,'cpu',0.001");
assignInputs(model,fixture.boxes,fixture.points);
add_block("simulink/Sinks/To Workspace",model+"/B", ...
    "VariableName","field","SaveFormat","Structure With Time");
add_block("simulink/Sinks/To Workspace",model+"/Pairs", ...
    "VariableName","pairs","SaveFormat","Array");
add_line(model,"Fld/1","B/1");
add_line(model,"Fld/2","Pairs/1");
set_param(model,"SolverType","Fixed-step","Solver","FixedStepDiscrete", ...
    "FixedStep","0.001","StopTime","0","ReturnWorkspaceOutputs","on");
set_param(model,"SimulationCommand","update");
file = fullfile(work,model+".slx");
save_system(model,file);
close_system(model,0);
load_system(file);
first = simulate(model,expected);
second = simulate(model,expected);

badPoints = fixture.points;
badPoints(1,:) = fixture.boxes(1,1:3);
assignInputs(model,fixture.boxes,badPoints);
assertRejected(@() sim(model),"strictly exterior");
assert(strcmp(get_param(model,"SimulationStatus"),"stopped"));
close_system(model,0);
assert(~bdIsLoaded(model));
load_system(file);
recovered = simulate(model,expected);
result = struct("first_bits",first,"repeat_bits",second,"recovery_bits",recovered, ...
    "far_pairs",0,"failure_cleanup",true);
end

function assignInputs(model,boxes,points)
workspace = get_param(model,"ModelWorkspace");
workspace.assignin("fldBoxes",boxes);
workspace.assignin("fldPoints",points);
end

function actual = simulate(model,expected)
output = sim(model);
actual = bits(output.field.signals.values);
assert(isequal(actual,expected),"CPU Fld must match the Python reference bitwise.");
assert(all(output.pairs(:,end)==0),"CPU Fld must have zero far pairs.");
end

function result = bits(array)
result = string(cellstr(num2hex(array(:))));
end

function result = callMex(command,backend)
result = radia_mex(char(command),char(backend));
end

function assertRejected(action,message)
try
    action();
catch exception
    assert(contains(getReport(exception,"extended","hyperlinks","off"),message), ...
        "Unexpected diagnostic: %s",getReport(exception));
    return
end
error('radia:stage:ExpectedFailure','Expected diagnostic containing %s.',message);
end

function closeOwned(model)
if bdIsLoaded(model), close_system(model,0); end
end
