function stageMinimalCpuPayload(mexPath, outputDirectory)
%STAGEMINIMALCPUPAYLOAD Generate the development stage for the CPU toolbox.
arguments
    mexPath (1,1) string {mustBeFile}
    outputDirectory (1,1) string
end

assert(~isfolder(outputDirectory) && ~isfile(outputDirectory), ...
    'radia:stage:Exists','Stage output already exists.');
source = fullfile(fileparts(fileparts(mfilename("fullpath"))),"matlab");
members = ["+radia/setup.m", "+radia/cuboidField.m", ...
    "+radia/hFromSegmentsComplex.m", "+radia/+simulink/configureFileGeneration.m", ...
    "radia_fld_sfun.m"];
mkdir(outputDirectory);
try
    for member = members
        target = fullfile(outputDirectory,member);
        folder = fileparts(target);
        if ~isfolder(folder), mkdir(folder); end
        copyfile(fullfile(source,member),target);
    end
    copyfile(mexPath,fullfile(outputDirectory,"radia_mex."+mexext));
    radia.simulink.buildLibrary(OutputDirectory=outputDirectory,MinimalCPU=true);
catch exception
    rmdir(outputDirectory,"s");
    rethrow(exception);
end
end
