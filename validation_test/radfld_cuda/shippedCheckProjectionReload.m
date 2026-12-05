function result=shippedCheckProjectionReload(meshPath)
%CHECKPROJECTIONRELOAD Reject handles from a previous MEX load.
% Caller supplies a public .vol checked against its label contract.
arguments
    meshPath (1,:) char
end
active=uint64(0);
cleanup=onCleanup(@cleanupOwned);
assert(radia_mex('cuda.projection','gpu','live_count')==0,'radia:ProjectionTest','Expected empty registry');
old=radia_mex('cuda.projection','gpu','create',meshPath,'hdiv',1);
active=old;
radia_mex('cuda.projection','gpu','destroy',old);active=uint64(0);
assert(radia_mex('cuda.projection','gpu','live_count')==0,'radia:ProjectionTest','Destroy leaked context');
clear radia_mex
fresh=radia_mex('cuda.projection','gpu','create',meshPath,'hdiv',1);
active=fresh;
assert(fresh~=old,'radia:ProjectionTest','Handle alias across MEX reload');
oldTargetsRejected=false;oldDestroyRejected=false;
try
    unused=radia_mex('cuda.projection','gpu','targets',old); %#ok<NASGU>
catch ex
    disp(ex.identifier); disp(ex.message);
    oldTargetsRejected=strcmp(ex.identifier,'radia:cuda:projection') && contains(ex.message,'Stale or wrong projection handle');
end
try
    radia_mex('cuda.projection','gpu','destroy',old);
catch ex
    disp(ex.identifier); disp(ex.message);
    oldDestroyRejected=strcmp(ex.identifier,'radia:cuda:projection') && contains(ex.message,'Stale or wrong projection handle');
end
assert(oldTargetsRejected && oldDestroyRejected,'radia:ProjectionTest','Stale handle accepted');
points=radia_mex('cuda.projection','gpu','targets',fresh);
assert(size(points,2)==3 && ~isempty(points) && all(isfinite(points),'all'), ...
    'radia:ProjectionTest','Fresh context unusable after stale rejection');
clear cleanup
assert(radia_mex('cuda.projection','gpu','live_count')==0,'radia:ProjectionTest','Cleanup leaked context');
result=struct('accepted',true,'old_targets_rejected',oldTargetsRejected, ...
    'old_destroy_rejected',oldDestroyRejected,'live_count',0, ...
    'scope','Checked handle lifecycle only; no GPU solver or performance acceptance');
    function cleanupOwned()
        if active~=0
            radia_mex('cuda.projection','gpu','destroy',active);
            active=uint64(0);
        end
    end
end
