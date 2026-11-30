function checkToolboxLifecycle(archive, stage, reportPath, expectedHash, oraclePath, backend)
%CHECKTOOLBOXLIFECYCLE Verify the owned install and exact payload, then uninstall.
arguments
    archive (1,1) string
    stage (1,1) string
    reportPath (1,1) string
    expectedHash (1,1) string
    oraclePath (1,1) string
    backend (1,1) string {mustBeMember(backend,["cpu","gpu"])}
end
uuid = "9ac2cc0b-8310-44e0-88d8-1587c9f78391";
before = matlab.addons.toolbox.installedToolboxes();
assert(isempty(before) || ~any(strcmpi({before.Guid},uuid)), 'radia:toolbox:ExistingInstall', ...
    'The qualification account already owns this toolbox UUID.');
assert(isempty(which('radia.setup')), 'radia:toolbox:Shadowed', ...
    'A Radia checkout or an existing installation is already on the MATLAB path.');
assert(strcmp(hashFile(archive), expectedHash), 'radia:toolbox:ArchiveDigest', ...
    'Archive differs from the A100 producer seal.');
info = matlab.addons.toolbox.installToolbox(archive);
cleanup = onCleanup(@() uninstallOwned(uuid));
assert(strcmpi(info.Guid,uuid), 'radia:toolbox:Guid', 'Unexpected toolbox UUID.');
expected = jsondecode(fileread(fullfile(stage,"toolbox-manifest.json")));
assert(string(info.Version) == string(expected.version), 'radia:toolbox:Version', ...
    'Installed toolbox version differs from the verified stage.');
resolved = string(which('radia.setup'));
assert(endsWith(resolved,filesep + "+radia" + filesep + "setup.m"), ...
    'radia:toolbox:Path', 'Installed entry does not resolve.');
root = fileparts(fileparts(resolved));
stagedFiles = dir(fullfile(stage,"**","*"));
stagedFiles = stagedFiles(~[stagedFiles.isdir]);
for entry = stagedFiles'
    staged = fullfile(entry.folder,entry.name);
    relative = extractAfter(string(staged),strlength(stage));
    installed = root + relative;
    assert(isfile(installed) && strcmp(hashFile(staged),hashFile(installed)), ...
        'radia:toolbox:Digest', 'Installed payload differs for %s.',relative);
end
pid = feature('getpid');
beforeContext = observeContext(pid);
pythonBefore = checkMatlabWithoutPython();
assert(~beforeContext, 'Fresh MATLAB already has a CUDA compute context.');
report = struct("schema","radia.simulink-toolbox-lifecycle.v2","installed",true, ...
    "backend",backend,"toolbox_sha256",expectedHash,"version",info.Version);
output = fileparts(reportPath);
validateInstalledFldBlock(getenv('RADIA_TOOLBOX_FLD_ORACLE'),root, ...
    fullfile(output,"fld-" + backend + ".json"),backend);
if backend == "cpu"
    assert(startsWith(string(which('radia.hFromSegmentsComplex')), root + filesep), ...
        'radia:toolbox:CPUShadowed', 'CPU field wrapper did not resolve to the installed toolbox.');
    assert(startsWith(string(which('radia_mex')), root + filesep), ...
        'radia:toolbox:MexShadowed', 'CPU MEX did not resolve to the installed toolbox.');
    fixture = jsondecode(fileread(oraclePath));
    assert(fixture.threads == 1);
    [realField, imagField] = radia.hFromSegmentsComplex( ...
        reshape(fixture.segments,[2,2,3]),reshape(fixture.points,[3,3]), ...
        fixture.real,fixture.imag,fixture.threads);
    cpu = check_installed(root,fullfile(fileparts(reportPath),'cpu-csr'),"cpu");
    bits = [string(cellstr(num2hex(realField(:)))), string(cellstr(num2hex(imagField(:))))];
    assert(isequal(bits,[string(fixture.real_bits(:)), string(fixture.imag_bits(:))]), 'radia:toolbox:BitwiseMismatch', ...
        'CPU MEX field differs from the Radia Python oracle.');
    report.cpu_csr = cpu;
    report.cpu_field_bitwise = true;
else
    csr = check_installed(root,fullfile(fileparts(reportPath),'cuda-csr'),"gpu");
    icReport = fullfile(fileparts(reportPath),'cuda-ic.json');
    validate_ic(getenv('RADIA_TOOLBOX_IC_ORACLE'),"",root,icReport);
    measureInstalledFldScale(root,getenv('RADIA_TOOLBOX_FLD_INPUTS'), ...
        fullfile(output,'fld-scale-raw.json'));
    report.cuda_csr = csr;
end
report.matlab_environment = struct('path',getenv('PATH'), ...
    'before',pythonBefore,'after',checkMatlabWithoutPython());
process = System.Diagnostics.Process.GetCurrentProcess();
modules = process.Modules;
for index = 0:double(modules.Count)-1
    item = modules.Item(index);
    name = char(item.ModuleName);
    assert(isempty(regexpi(name,'^python.*\.dll$','once')), ...
        'radia:toolbox:PythonDll', 'MATLAB acceptance caused a Python DLL to be loaded.');
end
report.matlab_python_free = true;
afterContext = observeContext(pid);
assert(afterContext == (backend == "gpu"), ...
    'Unexpected CUDA compute context state for %s, PID %d.',backend,pid);
report.cuda_context = struct('pid',pid,'before',beforeContext,'after',afterContext, ...
    'method','nvidia-smi compute process snapshots');
clear mex
clear cleanup
after = matlab.addons.toolbox.installedToolboxes();
assert(isequaln(before,after) && isempty(which('radia.setup')), ...
    'radia:toolbox:Uninstall', 'Toolbox registration or resolver path changed.');
report.uninstalled = true;
assert(strcmp(hashFile(archive), expectedHash), 'radia:toolbox:ArchiveDigest', ...
    'Toolbox archive changed during validation.');
fid = fopen(reportPath,'w','n','UTF-8');
assert(fid >= 0, 'radia:toolbox:Report', 'Could not write lifecycle result.');
closeReport = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report));
end

function uninstallOwned(uuid)
entries = matlab.addons.toolbox.installedToolboxes();
if isempty(entries), return; end
owned = entries(strcmpi({entries.Guid},uuid));
if isscalar(owned)
    matlab.addons.toolbox.uninstallToolbox(owned);
end
end

function value = hashFile(file)
fid = fopen(file,'rb');
assert(fid >= 0, 'radia:toolbox:Read', 'Could not read %s.',file);
cleanup = onCleanup(@() fclose(fid));
digest = java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid)
    digest.update(typecast(fread(fid,1048576,'*uint8'),'int8'));
end
value = lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end

function active = observeContext(pid)
[status, output] = system('nvidia-smi --query-compute-apps=pid --format=csv,noheader,nounits');
assert(status == 0,'Could not query A100 compute processes.');
rows = splitlines(strtrim(string(output)));
rows(rows == "") = [];
pids = str2double(rows);
assert(all(isfinite(pids)), 'Unexpected NVIDIA compute process output.');
active = any(pids == pid);
end

function state = checkMatlabWithoutPython()
assert(isempty(getenv('PYTHONHOME')) && isempty(getenv('PYTHONPATH')), ...
    'radia:toolbox:PythonEnvironment', 'Python environment variables must be unset.');
[status, ~] = system('where.exe python.exe pythonw.exe py.exe');
env = pyenv;
state = struct('status',string(env.Status),'version',string(env.Version), ...
    'interpreter_search_exit',status);
if status ~= 1 || state.status ~= "NotLoaded" || strlength(state.version) ~= 0
    path = getenv('RADIA_TOOLBOX_PYTHON_ENVIRONMENT');
    [fid,message] = fopen(path,'w','n','UTF-8');
    assert(fid >= 0,'%s',message);
    closer = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',jsonencode(struct('path',getenv('PATH'),'state',state)));
end
assert(status == 1, 'radia:toolbox:PythonOnPath', ...
    'Python executable discovery must report no interpreter.');
assert(state.status == "NotLoaded" && strlength(state.version) == 0, ...
    'radia:toolbox:PythonDetected', 'Expected unconfigured Python (empty version, NotLoaded); got %s, %s.', ...
    state.version,state.status);
end
