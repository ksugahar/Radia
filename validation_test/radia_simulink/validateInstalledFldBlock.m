function validateInstalledFldBlock(fixturePath, root, resultPath, backend)
arguments
    fixturePath (1,1) string
    root (1,1) string
    resultPath (1,1) string
    backend (1,1) string
end
for entry = ["radia_mex", "radia.gpu.cuboidField", "radia.simulink.buildFldBlock", "radia_fld_sfun"]
    assert(startsWith(string(which(entry)),root+filesep,IgnoreCase=true));
end
fixture=jsondecode(fileread(fixturePath));
models=["cuboid","opposed_cuboid_pair"];
result=struct('backend',backend,'cases',struct);
for name=models
    data=fixture.(name);
    model="radia_fld_validation_"+name+"_"+backend;
    assert(~bdIsLoaded(model));
    new_system(model);
    cleanup=onCleanup(@()closeOwned(model));
    ws=get_param(model,'ModelWorkspace');
    ws.assignin('radiaFldBoxes',data.boxes);
    ws.assignin('radiaFldPoints',data.points);
    radia.simulink.buildFldBlock(model,Backend=backend);
    add_block('simulink/Sinks/To Workspace',model+"/B",'VariableName','field', ...
        'SaveFormat','Structure With Time');
    add_block('simulink/Sinks/To Workspace',model+"/FarPairs",'VariableName','farPairs', ...
        'SaveFormat','Array');
    add_line(model,'Radia Fld/1','B/1');
    add_line(model,'Radia Fld/2','FarPairs/1');
    set_param(model,'SolverType','Fixed-step','Solver','FixedStepDiscrete', ...
        'FixedStep','0.001','StopTime','0','ReturnWorkspaceOutputs','on');
    set_param(model,'SimulationCommand','update');
    file=fullfile(fileparts(resultPath),model+".slx");
    save_system(model,file);close_system(model,0);
    load_system(file);
    clear cleanup
    [~,model]=fileparts(file);
    cleanup=onCleanup(@()closeOwned(model));
    worstRelative = 0;
    minimumPairs = inf;
    for i=1:2
        simOut=sim(model);
        b=reshape(simOut.field.signals.values,[],3);
        pairs=simOut.farPairs(end,end);
        assert(size(b,1)==size(data.points,1));
        bits=string(cellstr(num2hex(b(:))));
        relative=norm(b-data.field,'fro')/norm(data.field,'fro');
        worstRelative = max(worstRelative,relative);
        minimumPairs = min(minimumPairs,pairs);
        bitwise=isequal(bits,string(data.bits(:)));
        if backend=="cpu"
            assert(bitwise && pairs==0,'CPU Fld must match the Python reference bitwise.');
        else
            assert(isfinite(relative) && relative<=1e-8 && pairs>0,'CUDA Fld must meet relative L2 <= 1e-8 and execute far interactions. Actual relative L2 %.17g, expected <= 1e-8; far pairs %g.', relative,pairs);
        end
    end
    result.cases.(name)=struct('bitwise',bitwise,'relative_l2',worstRelative,'far_pairs',minimumPairs,'repeated_runs',2);
    clear cleanup
end
if backend=="gpu"
    device=gpuDevice();
    result.device=device.Name;
    assert(contains(device.Name,"A100"));
end
fid=fopen(resultPath,'w','n','UTF-8');assert(fid>=0);
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',jsonencode(result));
end

function closeOwned(model)
if bdIsLoaded(model), close_system(model,0); end
end
