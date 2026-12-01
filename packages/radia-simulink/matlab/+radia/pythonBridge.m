function response = pythonBridge(operation, request, options)
%PYTHONBRIDGE Run an explicit Python batch operation and record its outcome.
arguments
    operation (1,1) string {mustBeMember(operation,"prima.response")}
    request (1,1) struct
    options.Backend (1,1) string = ""
    options.RunDirectory (1,1) string = ""
end
assert(options.Backend == "python" && strlength(options.RunDirectory) > 0, ...
    "radia:bridge:Selection", "Specify Backend='python' and a new RunDirectory.");
assert(~isfolder(options.RunDirectory) && ~isfile(options.RunDirectory), ...
    "radia:bridge:RunExists", "RunDirectory already exists.");
[ok,message] = mkdir(options.RunDirectory);
assert(ok,"radia:bridge:RunDirectory","Cannot create RunDirectory: %s",message);
record = struct("backend","python","operation",operation,"status","failed");
clock = tic;
try
    code = [
        "import json"
        "import numpy as np"
        "from importlib.metadata import version"
        "from radia.prima_export import DescriptorPortModel"
        "radia_version = version('radia')"
        "if not radia_version.startswith('5.5.'):"
        "    raise RuntimeError('Expected Radia 5.5.x, got ' + radia_version)"
        "q = json.loads(request_json)"
        "def matrix(name):"
        "    item = q[name]"
        "    return np.asarray(item['values']).reshape(item['shape'], order='F')"
        "model = DescriptorPortModel(*(matrix(name) for name in ('E', 'A', 'B', 'C', 'D')), q['input_quantity'], q['port_names'])"
        "value = model.response(complex(q['s_real'], q['s_imag']))"
        "response_json = json.dumps(dict(real=value.real.tolist(), imag=value.imag.tolist(), radia_version=radia_version), allow_nan=False)"
    ];
    for name = ["E","A","B","C","D"]
        value = request.(name);
        validateattributes(value, "double", {"2d","real","finite"});
        request.(name) = struct("shape",size(value),"values",value(:));
    end
    request.port_names = cellstr(string(request.port_names));
    result = pyrun(join(code,newline),"response_json",request_json=char(jsonencode(request)));
    response = jsondecode(char(result));
    record.radia_version = response.radia_version;
    record.status = "passed";
catch failure
    record.error = failure.message;
    record.elapsed_seconds = toc(clock);
    writeRecord(options.RunDirectory,record);
    rethrow(failure)
end
record.elapsed_seconds = toc(clock);
writeRecord(options.RunDirectory,record);
end

function writeRecord(directory,record)
writelines(jsonencode(record),fullfile(directory,"result.json"),Encoding="UTF-8");
writelines(record.backend + " " + record.operation + " " + record.status, ...
    fullfile(directory,"run.log"),Encoding="UTF-8");
end
