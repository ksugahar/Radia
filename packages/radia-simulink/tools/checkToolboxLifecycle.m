function checkToolboxLifecycle(archive, stage, work, expectedHash, python)
%CHECKTOOLBOXLIFECYCLE Install the sealed archive in the owned MATLAB session.
arguments
    archive (1,1) string
    stage (1,1) string
    work (1,1) string
    expectedHash (1,1) string
    python (1,1) string
end

uuid = "9ac2cc0b-8310-44e0-88d8-1587c9f78391";
assert(strcmp(hashFile(archive),expectedHash),'radia:toolbox:ArchiveDigest', ...
    'Archive differs from the producer seal.');
assert(isempty(which("radia.setup")) && isempty(which("radia_mex")), ...
    'radia:toolbox:Shadowed','A Radia toolbox or checkout is already on the path.');
installRoot = fullfile(work,"addons");
assert(~isfolder(installRoot));
mkdir(installRoot);
% The runner gives this MATLAB process its own preferences and AppData.
matlab.internal.addons.install_location.set(installRoot);
before = matlab.addons.installedAddons();
assert(~any(strcmpi(before.Identifier,uuid)),'radia:toolbox:ExistingInstall', ...
    'The candidate GUID is already registered.');
cleanup = onCleanup(@() uninstallOwned(uuid));
info = matlab.addons.toolbox.installToolbox(archive);
manifest = jsondecode(fileread(fullfile(stage,"toolbox-manifest.json")));
assert(strcmpi(info.Guid,uuid) && string(info.Version) == string(manifest.version));

resolved = string(which("radia.setup"));
assert(startsWith(resolved,installRoot+filesep,IgnoreCase=true) && ...
    endsWith(resolved,filesep+"+radia"+filesep+"setup.m"));
root = fileparts(fileparts(resolved));
staged = relativeFiles(stage);
packagingResources = ["resources/addons_core.xml","resources/matlab_path_entries.xml", ...
    "resources/screenshot.png"];
installed = replace(relativeFiles(root),filesep,"/");
assert(isequal(sort([replace(staged,filesep,"/"),packagingResources]),installed), ...
    'radia:toolbox:Inventory','Installed file inventory differs from the sealed stage.');
for relative = staged
    assert(strcmp(hashFile(fullfile(stage,relative)),hashFile(fullfile(root,relative))), ...
        'radia:toolbox:Digest','Installed payload differs for %s.',relative);
end
tools = fileparts(mfilename("fullpath"));
rmpath(tools);
restoreTools = onCleanup(@() addpath(tools));
assert(startsWith(string(which("startWheelMatlabRuntime")),root+filesep,IgnoreCase=true));
startWheelMatlabRuntime(python);
clear restoreTools
checkMinimalCpuPayload(root,work);
modules = recordWheelMatlabModules(python,fullfile(work,"runtime-modules.json"),@hashFile);
mex = modules(strcmpi({modules.name},"radia_mex.mexw64"));
assert(isscalar(mex) && strcmpi(string(mex.path),fullfile(root,"radia_mex.mexw64")) && ...
    strcmp(mex.sha256,hashFile(fullfile(stage,"radia_mex.mexw64"))), ...
    'radia:toolbox:LoadedMex','Loaded MEX differs from the sealed payload.');
cuda = "^(nvcuda|cudart|cublas|cusolver|cusparse|cudss|cufft|curand)";
assert(~any(cellfun(@(name) ~isempty(regexpi(name,cuda,'once')),{modules.name})), ...
    'radia:toolbox:CudaRuntime','A CUDA runtime was loaded during CPU acceptance.');
clear radia_mex
clear cleanup
after = matlab.addons.installedAddons();
assert(isequaln(before,after) && isempty(which("radia.setup")) && isempty(which("radia_mex")), ...
    'radia:toolbox:Uninstall','Toolbox registration or resolver remains after uninstall.');
assert(~isfolder(root),'radia:toolbox:Uninstall','Installed payload remains after uninstall.');
assert(strcmp(hashFile(archive),expectedHash));

report = jsondecode(fileread(fullfile(work,"lifecycle.json")));
report.installed = true;
report.uninstalled = true;
report.cuda_runtime_loaded = false;
report.source_sha = manifest.source_sha;
report.version = manifest.version;
report.toolbox_sha256 = expectedHash;
report.mex_sha256 = mex.sha256;
report.matlab_version = string(version());
report.matlab_release = "R"+string(version("-release"));
fid = fopen(fullfile(work,"installed.json"),"w","n","UTF-8");
assert(fid >= 0);
closeReport = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report));
end

function relative = relativeFiles(root)
entries = dir(fullfile(root,"**","*"));
entries = entries(~[entries.isdir]);
paths = fullfile(string({entries.folder}),string({entries.name}));
relative = sort(extractAfter(paths,strlength(root)+1));
end

function uninstallOwned(uuid)
clear radia_mex
entries = matlab.addons.installedAddons();
owned = entries(strcmpi(entries.Identifier,uuid),:);
if height(owned) == 1
    matlab.addons.uninstall(owned.Identifier,owned.Version);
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
