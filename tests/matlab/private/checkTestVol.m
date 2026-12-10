function report = checkTestVol(mesh, boundary, material)
%CHECKTESTVOL Validate a generated test mesh through the production checker.
python = string(getenv("RADIA_PYTHON_EXECUTABLE"));
if strlength(python) == 0
    python = "python";
end
script = fullfile(fileparts(mfilename("fullpath")), "check_test_vol.py");
command = compose("""%s"" ""%s"" ""%s"" ""%s"" ""%s""", ...
    python, string(script), string(mesh), string(boundary), string(material));
[status, output] = system(command);
assert(status == 0, "radia:test:VolCheck", "Test mesh check failed: %s", output);
report = radia.simulink.validateVolFiles(string(mesh));
end
