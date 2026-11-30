function library = install_radia_simulink(options)
%INSTALL_RADIA_SIMULINK Configure Radia and optionally open its block library.
arguments
    options.OpenLibrary (1,1) logical = true
end
matlabRoot = fileparts(mfilename("fullpath"));
addpath(matlabRoot, "-begin");
radia.setup();
library = fullfile(matlabRoot, "radia_simulink_library.slx");
if options.OpenLibrary
    load_system(library);
    open_system("radia_simulink_library");
end
end
