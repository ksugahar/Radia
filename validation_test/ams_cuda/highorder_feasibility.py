"""High-order CPU BDDC+AMS validation fixtures.

This does not implement or certify high-order MATLAB/mexcuda FE assembly.
"""
from pathlib import Path
import argparse,hashlib,json,os,sys,time,statistics,socket

def main(args):
    if not args.cpu_only:
        raise RuntimeError('CUDA MEX feasibility is paused until an affordable GPU host exists. No GPU host is assigned.')
    job=args.job.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    os.environ.update(OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_THREADING_LAYER='SEQUENTIAL')
    import netgen
    net=Path(netgen.__file__).parent
    paths=[job/'runtime',net,net.parent/'ngsolve_openblas',Path(sys.prefix)/'bin',Path(sys.base_prefix)]
    os.environ['PATH']=os.pathsep.join(map(str,paths))+os.pathsep+os.environ['PATH']
    handles=[os.add_dll_directory(str(p)) for p in paths if p.is_dir()]
    import numpy as np,ngsolve as ng,psutil
    sys.path.insert(0,str(job/'cpu'));import ams
    sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
    record=dict(schema='radia.ams-highorder-feasibility.v1',host=socket.gethostname(),cases=[],
        scope='CPU BDDC+AMS1/16 on CPU-assembled HCurl systems',
        GPU_FE_assembly_supported=False,unsupported_reason='assembleHCurl supports only affine lowest-order tetrahedra',
        fixed_threads=[1,16],blas_threads=1,ngsolve=ng.__version__,numpy=np.__version__,
        native_cpu_sha256=sha(ams.__file__),
        formal_wheel_accepted=False,all_routes_passed=False)
    scales=[1.,2.,.5,1.]
    try:
        meshfile=job/'10000.vol';contract=json.loads((job/'10000.check.json').read_text())
        if not contract['passed'] or contract['input_sha256']!=sha(meshfile):raise RuntimeError('Checked mesh identity failed')
        for order in (2,3):
            case=dict(order=order,mesh_sha256=sha(meshfile),cpu=[]);record['cases'].append(case)
            ng.SetNumThreads(1);mesh=ng.Mesh(str(meshfile));space=ng.HCurl(mesh,order=order,nograds=True,dirichlet='.*');u,v=space.TnT()
            full=ng.BilinearForm(space,symmetric=True);full+=(ng.curl(u)*ng.curl(v)+u*v)*ng.dx
            rhs=ng.LinearForm(space);rhs+=ng.CoefficientFunction((1,0,0))*v*ng.dx
            with ng.TaskManager():full.Assemble();rhs.Assemble()
            free=np.asarray(list(space.FreeDofs()),dtype=bool);rhs.vec.FV().NumPy()[~free]=0
            with ng.TaskManager():inverse=full.mat.Inverse(space.FreeDofs(),inverse='sparsecholesky');ref=rhs.vec.CreateVector();ref.data=inverse*rhs.vec
            reference=ref.FV().NumPy().copy();del inverse
            case.update(total_dofs=space.ndof,free_dofs=int(free.sum()))
            def validate(values):
                values=np.asarray(values);values=values[:,None] if values.ndim==1 else values;checks=[]
                for k in range(values.shape[1]):
                    vec=rhs.vec.CreateVector();vec.FV().NumPy()[:]=values[:,k]
                    applied=vec.CreateVector()
                    with ng.TaskManager():applied.data=full.mat*vec
                    error=float(np.linalg.norm(values[:,k]-scales[k]*reference)/np.linalg.norm(scales[k]*reference))
                    residual=float(np.linalg.norm((applied.FV().NumPy()-scales[k]*rhs.vec.FV().NumPy())[free])/np.linalg.norm(scales[k]*rhs.vec.FV().NumPy()[free]))
                    if not np.isfinite(error+residual) or error>1e-7 or residual>1e-6:raise RuntimeError(f'Independent true residual/parity failed {error} {residual}')
                    checks.append(dict(solution_relative=error,true_relative_residual=residual))
                return checks
            case['reference_check']=validate(reference)
            for threads in (1,16):
                item=dict(threads=threads,preconditioner='NGSolve BDDC with coarsetype=radia_ams',status='pending',process_rss_before=psutil.Process().memory_info().rss);case['cpu'].append(item)
                try:
                    guard= {'scope':'Build-host CPU-only feasibility, not GPU performance evidence'}
                    ng.SetNumThreads(threads);timer=time.perf_counter();m=ng.Mesh(str(meshfile));s=ng.HCurl(m,order=order,nograds=True,dirichlet='.*');uu,vv=s.TnT()
                    item['mesh_space_seconds']=time.perf_counter()-timer
                    a=ng.BilinearForm(s,symmetric=True,condense=True);a+=(ng.curl(uu)*ng.curl(vv)+uu*vv)*ng.dx
                    b=ng.LinearForm(s);b+=ng.CoefficientFunction((1,0,0))*vv*ng.dx
                    p=ng.Preconditioner(a,'bddc',coarsetype='radia_ams',inverse='sparsecholesky',coarseflags={'cycles':1,'lean_coarse':0,'print_level':0})
                    timer=time.perf_counter()
                    with ng.TaskManager():a.Assemble();b.Assemble()
                    item['assembly_and_preconditioner_seconds']=time.perf_counter()-timer
                    b.vec.FV().NumPy()[~np.asarray(list(s.FreeDofs()),dtype=bool)]=0
                    item['preconditioner_setup_seconds']=None
                    item['phase_limitation']='BDDC local contributions/coarse setup occur during NGSolve assembly; no fabricated disjoint timer'
                    item['coarse_statistics']=ams.AMSCoarseStats()
                    values=[];seconds=[];iterations=[]
                    for scale in scales:
                        timer=time.perf_counter();scaled=b.vec.CreateVector();scaled.data=scale*b.vec
                        with ng.TaskManager():
                            condensed=scaled.CreateVector();condensed.data=scaled+a.harmonic_extension_trans*scaled
                            solver=ng.CGSolver(a.mat,pre=p,tol=1e-12,maxiter=20000);x=scaled.CreateVector();x.data=solver*condensed
                            x.data+=a.harmonic_extension*x;x.data+=a.inner_solve*scaled
                        values.append(x.FV().NumPy().copy());seconds.append(time.perf_counter()-timer);iterations.append(int(solver.GetSteps()))
                    item.update(status='passed',solve_seconds=seconds,iterations=iterations,warm_reuse_median_seconds=statistics.median(seconds[1:]),independent=validate(np.column_stack(values)),idle_before=guard)
                except Exception as ex:item.update(status='failed',error=repr(ex));print('CPU feasibility FAILED',order,threads,repr(ex),flush=True)
                finally:item.update(process_rss_after=psutil.Process().memory_info().rss,memory_definition='Process RSS endpoints including retained independent reference; not transient peak')
                print('CPU feasibility',order,threads,item['status'],flush=True)
        record['evaluated']=True
        record['all_routes_passed']=all(all(x['status']=='passed' for x in c['cpu']) for c in record['cases'])
    except Exception as ex:record['error']=repr(ex);raise
    finally:
        (out/'result.json').write_text(json.dumps(record,indent=2,allow_nan=False,default=lambda v:v.tolist() if hasattr(v,'tolist') else str(v))+'\n')
    if not record['all_routes_passed']:raise RuntimeError('Some high-order routes failed; see explicit per-route evidence, no fallback')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--job',required=True,type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--cpu-only',action='store_true');main(p.parse_args())
