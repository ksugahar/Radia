function requireMexCommands(testCase, required)
%REQUIREMEXCOMMANDS Defer only commands explicitly pending in the manifest.
repoRoot = fileparts(fileparts(fileparts(fileparts(mfilename("fullpath")))));
manifest = jsondecode(fileread(fullfile(repoRoot, "packages", ...
    "radia-simulink", "mex_command_manifest.json")));
entries = manifest.commands;
if ~iscell(entries)
    entries = num2cell(entries);
end
available = string(radia.internal.callMex("api.commands"));
pending = strings(0,1);
for command = required
    if any(available == command)
        continue
    end
    matches = cellfun(@(entry) string(entry.native_command) == command, entries);
    assertEqual(testCase, nnz(matches), 1, "Manifest entry for " + command);
    entry = entries{matches};
    status = string(entry.status);
    assertTrue(testCase, status == "pending_decision" || startsWith(status,"waiting_"), ...
        "MEX omits " + command + " with manifest status " + status);
    pending(end+1,1) = command; %#ok<AGROW>
end
assumeEmpty(testCase, pending, "MEX commands pending in manifest: " + join(pending,", "));
end
