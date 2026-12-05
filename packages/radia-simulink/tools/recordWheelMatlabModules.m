function modules = recordWheelMatlabModules(python, reportPath)
%RECORDWHEELMATLABMODULES Inventory the native providers loaded in this process.
arguments
    python (1,1) string
    reportPath (1,1) string
end
root = fileparts(fileparts(python));
command = sprintf(['powershell.exe -NoProfile -Command "$ErrorActionPreference=''Stop''; ' ...
    'Get-Process -Id %d | Select-Object -ExpandProperty Modules | ForEach-Object {' ...
    '[pscustomobject]@{name=$_.ModuleName;path=$_.FileName;' ...
    'sha256=if($_.ModuleName -match ''blas|lapack|mkl|iomp|vcomp|libomp|libgomp|^ng(core|lib)|libngsolve|^python|^cu|^nv'')' ...
    '{(Get-FileHash -LiteralPath $_.FileName).Hash.ToLowerInvariant()}}} | ConvertTo-Json -Compress"'], ...
    feature('getpid'));
[status, output] = system(command);
assert(status == 0, 'radia:toolbox:ModuleInventory', '%s', output);
modules = jsondecode(output);
fid = fopen(reportPath,'w','n','UTF-8');
assert(fid >= 0, 'radia:toolbox:ModuleInventory', 'Could not write the module inventory.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(modules));
for name = ["ngcore.dll","nglib.dll","libngsolve.dll","openblas.dll"]
    selected = modules(strcmpi({modules.name},name));
    assert(isscalar(selected) && startsWith(string(selected.path),root + filesep,IgnoreCase=true), ...
        'radia:toolbox:WheelModule', 'Expected one %s from the isolated venv.',name);
end
mkl = modules(strcmpi({modules.name},"mkl_rt.3.dll"));
assert(isscalar(mkl) && strcmpi(string(mkl.path),fullfile(root,"Library","bin","mkl_rt.3.dll")), ...
    'radia:toolbox:WheelModule', 'Radia must resolve the pip LP64 oneMKL runtime.');
end
