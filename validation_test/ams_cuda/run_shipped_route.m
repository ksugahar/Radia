function run_shipped_route
j=getenv('RADIA_ROUTE_INPUT'); e=getenv('RADIA_ROUTE_OUTPUT');
r=getenv('RADIA_REPO'); route=getenv('RADIA_ROUTE');
p=string(getenv('RADIA_TOOLBOX_WHEEL_PYTHON'));
addpath(fullfile(r,'packages','radia-simulink','tools'));
startWheelMatlabRuntime(p);
addpath(fullfile(r,'packages','radia-simulink','matlab'));
addpath(getenv('RADIA_ROUTE_MEX'),'-begin');
addpath(fullfile(r,'validation_test','ams_cuda'));
addpath(fullfile(r,'validation_test','ih_cuda')); addpath(fullfile(r,'validation_test','radfld_cuda'),'-end');
mex=which('radia_mex'); assert(strcmpi(mex,fullfile(getenv('RADIA_ROUTE_MEX'),'radia_mex.mexw64')));
result=struct('route',route,'mex',mex,'accepted',false); start=tic;
try
 switch route
 case 'ams'
  labels=["back","front","left","right","top","bottom"];
  for h=[0.5 0.35]
   status=radia_mex('cuda.ams','gpu','resident_status');
   obj=radia.gpu.HCurlSystem(fullfile(j,sprintf('cube-%g.vol',h)),labels,CurrentDensity=[1 0 0]);
   clean=onCleanup(@()delete(obj));
   [solution,info]=obj.solve(ReturnOnGPU=false);
   writeResult(sprintf('ams-%g-first.json',h),struct('solution',solution,'info',info,'setup',obj.SetupInfo));
   [solution,reuse]=obj.solve(CurrentScale=.5,ReturnOnGPU=false);
   writeResult(sprintf('ams-%g-reuse.json',h),struct('solution',solution,'info',reuse));
   [zero,zinfo]=obj.solve(CurrentScale=0,ReturnOnGPU=false);
   assert(all(zero==0)&&zinfo.linear.true_relative_residual==0);
   assert(obj.SetupInfo.ams_setup.hierarchy_built==1&&info.linear.hierarchy_built==0&&reuse.linear.hierarchy_built==0&&info.linear.hierarchy_refreshed==0&&reuse.linear.hierarchy_refreshed==0);
   assert(obj.SetupInfo.assembly.matrix_h2d_bytes==0&&obj.SetupInfo.assembly.matrix_d2h_bytes==0);
   clear clean;
   assert(isequal(status,radia_mex('cuda.ams','gpu','resident_status')));
  end
  labels=["back","front","left","right","top","bottom"];
  status=radia_mex('cuda.ams','gpu','resident_status');
  [solution,info]=radia.gpu.solveHCurl(fullfile(j,'cube-0.35.vol'),labels,Gamma=4,CurrentDensity=[20 0 0],ReturnOnGPU=false);
  writeResult('ams-nonlinear-solution.json',struct('solution',solution,'info',info));
  assert(isequal(status,radia_mex('cuda.ams','gpu','resident_status')));
  assert(info.assembly.matrix_d2h_bytes==0 && info.assembly.matrix_h2d_bytes==0);
  assert(info.hierarchy_builds==1 && info.hierarchy_refreshes>=1);
 case 'ih'
  artifact=fileparts(mex);
  result.persistent=shippedCheckPersistentElementESIM(artifact,fullfile(e,'ih-persistent'));
  result.complete=shippedCheckCompletePEECBEM(artifact,fullfile(e,'ih-complete'));
  assert(result.complete.accepted, 'Complete PEEC-BEM smoke failed');

  result.thermal=shippedCheckRealThermalRegression(fullfile(j,'ih-thermal-fixture.json'));

 case 'projection'
  mesh=fullfile(j,'cube-0.5.vol');
  cloud=jsondecode(fileread(fullfile(j,'projection-far-cloud.json')));
  result.precision=shippedCompareProjectionPrecision(mesh,cloud.xyz,cloud.q,fullfile(e,'projection-precision.json'));
    shippedProjectionAnalytic(mesh,e);
  result.reload=shippedCheckProjectionReload(mesh);
 otherwise
  error('Unknown shipped route %s',route);
 end
 result.accepted=true;
catch ex
 result.error=getReport(ex,'extended','hyperlinks','off');
 disp(result.error);
end
result.wall_seconds=toc(start);
writeResult('matlab.json',result);
assert(result.accepted);
    function writeResult(name,value)
        handle=fopen(fullfile(e,name),'w','n','UTF-8');
        assert(handle>=0);
        close=onCleanup(@()fclose(handle));
        fprintf(handle,'%s\n',jsonencode(value));
    end
end
