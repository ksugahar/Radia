function packageToolboxCandidate(stage, output)
%PACKAGETOOLBOXCANDIDATE Package the verified native staging directory.
arguments
    stage (1,1) string
    output (1,1) string
end
assert(string(version('-release')) == "2026a" && string(computer('arch')) == "win64", ...
    'radia:toolbox:Platform', 'Use MATLAB R2026a on Windows x64.');
assert(isfolder(stage) && ~isfile(output) && endsWith(output,".mltbx"), ...
    'radia:toolbox:Paths', 'Expected an existing stage and a new .mltbx path.');
manifest = jsondecode(fileread(fullfile(stage,"toolbox-manifest.json")));
opts = matlab.addons.toolbox.ToolboxOptions(stage, "9ac2cc0b-8310-44e0-88d8-1587c9f78391");
opts.ToolboxName = "Radia Simulink";
opts.ToolboxVersion = string(manifest.version);
opts.Description = "CPU exterior cuboid Fld and complex filament H. Requires "+string(manifest.radia_requirement)+" in a MATLAB-compatible Python environment.";
opts.ToolboxMatlabPath = {char(stage)};
opts.MinimumMatlabRelease = "R2026a";
opts.MaximumMatlabRelease = "R2026a";
opts.SupportedPlatforms.Win64 = true;
opts.SupportedPlatforms.Glnxa64 = false;
opts.SupportedPlatforms.Mac = false;
opts.SupportedPlatforms.MatlabOnline = false;
opts.OutputFile = output;
matlab.addons.toolbox.packageToolbox(opts);
assert(isfile(output), 'radia:toolbox:Output', 'Toolbox file missing after packaging.');
end
