"""Analytic sphere layer potentials and circular-current Biot-Savart checks."""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
import numpy as np
from scipy.io import savemat,loadmat

def main(args):
    root=Path(__file__).resolve().parents[2];out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    record=dict(schema='radia.fmm-physical-adapters.v1',accepted=False,timing_accepted=False,
        scope='smooth sphere potentials and axial circular current; not singular Galerkin traces or full FEM-BEM solve')
    try:
        mu,wm=np.polynomial.legendre.leggauss(24);phi=(np.arange(48)+.5)*2*np.pi/48
        z=np.repeat(mu,48);theta=np.tile(phi,24);sphere=np.column_stack([np.sqrt(1-z*z)*np.cos(theta),np.sqrt(1-z*z)*np.sin(theta),z]);weights=np.repeat(wm,48)*2*np.pi/48
        rng=np.random.default_rng(1247);directions=rng.normal(size=(64,3));directions/=np.linalg.norm(directions,axis=1)[:,None]
        outside=directions*np.linspace(1.8,3,64)[:,None];inside=directions[:32]*.3;targets=np.vstack([outside,inside])
        count=2048;angle=(np.arange(count)+.5)*2*np.pi/count;coil=np.column_stack([np.cos(angle),np.sin(angle),np.zeros(count)])
        current=np.column_stack([-np.sin(angle),np.cos(angle),np.zeros(count)])*2*np.pi/count
        height=np.linspace(.2,2,64);coilTargets=np.column_stack([np.zeros(64),np.zeros(64),height])
        savemat(out/'input.mat',dict(sphere=sphere,weights=weights[:,None],targets=targets,coil=coil,current=current,coilTargets=coilTargets))
        receipt=json.loads((args.binary/'build.json').read_text());record['build']=receipt
        if hashlib.sha256((args.binary/'radia_mex.mexw64').read_bytes()).hexdigest()!=receipt['binary_sha256']:raise RuntimeError('Binary hash mismatch')
        prefs = out / "prefs"
        prefs.mkdir()
        env = dict(
            os.environ,
            MATLAB_PREFDIR=str(prefs),
            RADIA_TOOLBOX_WHEEL_PYTHON=sys.executable,
            RADIA_FMM_HARNESS=str(Path(__file__).resolve().parent),
            RADIA_FMM_TOOLS=str(root / "packages/radia-simulink/tools"),
            RADIA_FMM_TOOLBOX=str(root / "packages/radia-simulink/matlab"),
            RADIA_FMM_BINARY=str(args.binary.resolve()),
            RADIA_FMM_INPUT=str(out / "input.mat"),
            RADIA_FMM_OUTPUT=str(out / "output.mat"),
        )
        command = (
            "addpath(getenv('RADIA_FMM_TOOLS'));"
            "startWheelMatlabRuntime(string(getenv('RADIA_TOOLBOX_WHEEL_PYTHON')));"
            "addpath(getenv('RADIA_FMM_HARNESS'));"
            "fmm_physics(getenv('RADIA_FMM_INPUT'),getenv('RADIA_FMM_BINARY'),"
            "getenv('RADIA_FMM_TOOLBOX'),getenv('RADIA_FMM_OUTPUT'));"
        )
        subprocess.run(
            [str(args.matlab.resolve()), "-wait", "-batch", command,
             "-logfile", str(out / "matlab.log")],
            cwd=out, env=env, check=True,
        )
        result=loadmat(out/'output.mat',simplify_cells=True);r=np.linalg.norm(targets,axis=1)
        expectedSL=np.where(r>1,1/r,1.);expectedDL=np.where(r>1,0.,-1.)
        expectedB=np.column_stack([np.zeros(64),np.zeros(64),1.25663706212e-6/(2*(1+height**2)**1.5)])
        expectedCloud=np.zeros_like(targets);expectedCloud[:64]=4*np.pi*outside/np.linalg.norm(outside,axis=1)[:,None]**3
        metrics=dict(single_layer_max_absolute=float(np.max(np.abs(result['slPotential']-expectedSL))),
            double_layer_max_absolute=float(np.max(np.abs(result['dlPotential']-expectedDL))),
            B_relative=float(np.linalg.norm(result['B']-expectedB)/np.linalg.norm(expectedB)),
            A_axis_max_absolute=float(np.max(np.abs(result['A']))),
            cloud_relative=float(np.linalg.norm(result['cloudField']-expectedCloud)/np.linalg.norm(expectedCloud)))
        record.update(metrics=metrics,report=result['report'])
        if max(metrics[k] for k in ('single_layer_max_absolute','double_layer_max_absolute','B_relative','cloud_relative'))>1e-5:raise RuntimeError('Independent analytic physical adapter gate failed')
        if metrics['A_axis_max_absolute']>1e-10:raise RuntimeError('Vector potential symmetry gate failed')
        record['accepted']=True;print(json.dumps(metrics,indent=2),flush=True)
    except BaseException as e:record['error']=repr(e);raise
    finally:
        (out/'result.json').write_text(json.dumps(record,indent=2,default=lambda v:v.tolist() if isinstance(v,np.ndarray) else v.item())+'\n',encoding='utf-8')
if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("out", "binary", "matlab"):
        p.add_argument(f"--{name}", type=Path, required=True)
    main(p.parse_args())
