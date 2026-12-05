function shippedProjectionAnalytic(mesh,e)
for kind=["hdiv","hcurl","vectorh1"]
    token=radia_mex('cuda.projection','gpu','create',mesh,char(kind),1);
    cleanup=onCleanup(@()radia_mex('cuda.projection','gpu','destroy',token));
    [v,cache,info]=shippedProjectBatchedField(token,@(p)p,"analytic-v1");
    [v2,~,reused]=shippedProjectBatchedField(token,@(p)error('cache miss'),"analytic-v1",cache);
    assert(isequal(v,v2)&&reused.evaluation.reused);
    f=fopen(fullfile(e,"projection-"+kind+".json"),'w'); writer=onCleanup(@()fclose(f));
    fprintf(f,'%s\n',jsonencode(struct('coefficients',v,'repeat_equal',true,'targets',info.target_count,'native_seconds',info.native_interpolation_seconds)));
    clear writer cleanup
end
assert(radia_mex('cuda.projection','gpu','live_count')==0);
end
