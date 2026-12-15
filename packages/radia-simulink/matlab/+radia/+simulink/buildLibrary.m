function libraryPath = buildLibrary(options)
%BUILDLIBRARY Generate the native Simulink library.
arguments
    options.MinimalCPU (1,1) logical = false
    options.OutputDirectory (1,1) string = fileparts(fileparts(fileparts(mfilename('fullpath'))))
end
outputDirectory = options.OutputDirectory;
name = "radia_simulink_library";
libraryPath = fullfile(outputDirectory,name+".slx");
assert(isfolder(outputDirectory) && ~isfile(libraryPath), ...
    'radia:library:Output','Generate into a directory without an existing library.');
assert(~bdIsLoaded(name),'radia:library:Loaded','Close the existing library first.');
new_system(name,"Library");
cleanup = onCleanup(@() close_system(name,0));
if options.MinimalCPU
    fld = radia.simulink.buildFldBlock(name,Backend="cpu", ...
        BoxesExpression="[0 0 0 .01 .01 .01 0 0 1e6]",PointsExpression="[0 0 .02]");
    set_param(fld,"Position",[70 60 220 115],"Name","CPU Fld");
else
    addDevelopmentBlocks(name);
end
set_param(name,"Lock","on");
save_system(name,libraryPath);
end

function addDevelopmentBlocks(name)
systemExpression = "struct('row_pointers',int32([0;2;5;7])," + ...
    "'columns',int32([0;1;0;1;2;1;2]),'values',[2;-1;-1;2;-1;-1;2]," + ...
    "'inverse_diagonal',[.5;.5;.5])";
backends = ["CPU","CUDA"];
for index = 1:numel(backends)
    label = backends(index);
    if label == "CPU"
        backend = "cpu";
    else
        backend = "gpu";
    end
    pcg = radia.simulink.buildCudaPCGBlock(name,Backend=backend,SystemExpression=systemExpression);
    set_param(pcg,"Position",[70 60+100*(index-1) 220 115+100*(index-1)], ...
        "Name",label+" CSR-PCG");
    fld = radia.simulink.buildFldBlock(name,Backend=backend, ...
        BoxesExpression="[0 0 0 .01 .01 .01 0 0 1e6]",PointsExpression="[0 0 .02]");
    set_param(fld,"Position",[300 60+100*(index-1) 450 115+100*(index-1)], ...
        "Name",label+" Fld");
end
end
