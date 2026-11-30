function reports = validateVolFiles(volFiles, options)
%VALIDATEVOLFILES Verify previously generated, hash-bound check-vol reports.
% The offline producer adds mesh_sha256 and, for a strict label contract,
% contract_sha256 to the passing check-vol JSON. MATLAB only reads that file.
arguments
    volFiles (:,1) string
    options.ReportDirectory (1,1) string = ""
    options.Contract (1,1) string = ""
end
reports = strings(size(volFiles));
contractHash = "";
if strlength(options.Contract) > 0
    contract = radia.simulink.fileFingerprint(options.Contract);
    contractHash = string(contract.sha256);
end
for k = 1:numel(volFiles)
    [directory,stem] = fileparts(volFiles(k));
    if strlength(options.ReportDirectory) > 0
        directory = options.ReportDirectory;
    end
    report = fullfile(directory,stem+".vol-check.json");
    assert(isfile(report),'radia:simulink:VolCheckMissing', ...
        'A stored mesh check is required: %s.',report);
    evidence = jsondecode(fileread(report));
    mesh = radia.simulink.fileFingerprint(volFiles(k));
    assert(isfield(evidence,'passed') && isequal(evidence.passed,true) && ...
        isfield(evidence,'mesh_sha256') && string(evidence.mesh_sha256) == mesh.sha256, ...
        'radia:simulink:VolCheckFailed','Stored mesh check failed or does not match %s.',volFiles(k));
    if strlength(contractHash) > 0
        assert(isfield(evidence,'contract_sha256') && string(evidence.contract_sha256) == contractHash, ...
            'radia:simulink:VolCheckContract','Stored mesh check does not match the label contract.');
    end
    reports(k) = report;
end
end
