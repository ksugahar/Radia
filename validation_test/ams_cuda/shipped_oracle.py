from pathlib import Path
import argparse
import json
import sys
import numpy as np
import ngsolve as ng
import runpy
from netgen.csg import unit_cube
from ams_oracle_errors import checked_errors

parser=argparse.ArgumentParser()
parser.add_argument("job",type=Path)
parser.add_argument("evidence",type=Path)
parser.add_argument("contract",type=Path)
parser.add_argument("stage",choices=["prepare","compare"])
parser.add_argument('route', choices=['ams', 'projection', 'all'])
a=parser.parse_args()
if a.stage=="prepare":
    checker=a.contract.parents[2]/"src/radia/vol_check.py"
    check_consistency=runpy.run_path(str(checker))["check_consistency"]
ng.SetNumThreads(1)
rows=[]
for h in ((0.5,0.35) if a.stage == 'prepare' or a.route == 'ams' else ()):
    vol=a.job / f"cube-{h}.vol"
    if a.stage=="prepare":
        mesh=ng.Mesh(unit_cube.GenerateMesh(maxh=h))
        mesh.ngmesh.SetMaterial(1,"domain")
        mesh.ngmesh.Save(str(vol))
        checked=check_consistency(vol,contract=a.contract,strict_labels=True)
        (a.evidence/f"cube-{h}-check.json").write_text(json.dumps(checked,indent=2)+"\n",encoding="utf-8")
        if not checked["passed"]:
            raise RuntimeError("Mesh failed existing check-vol contract")
        continue
    mesh=ng.Mesh(str(vol))
    fes=ng.HCurl(mesh,order=1,nograds=True,dirichlet=".*")
    u,v=fes.TnT()
    f=ng.LinearForm(fes)
    f+=ng.CoefficientFunction((1,0,0))*v*ng.dx
    b=ng.BilinearForm(fes)
    b+=(ng.curl(u)*ng.curl(v)+u*v)*ng.dx
    with ng.TaskManager():
        b.Assemble()
        f.Assemble()
        inverse=b.mat.Inverse(fes.FreeDofs(),inverse="sparsecholesky")
        reference=f.vec.CreateVector()
        reference.data=inverse*f.vec
    mask=np.array(list(fes.FreeDofs()),dtype=bool)
    for name,scale in (("first",1),("reuse",0.5)):
        file=a.evidence/f"ams-{h}-{name}.json"
        native=json.loads(file.read_text())
        values=np.array(native["solution"])
        probe=f.vec.CreateVector()
        probe.FV().NumPy()[:]=values
        applied=f.vec.CreateVector()
        applied.data=b.mat*probe
        expect=scale*reference.FV().NumPy()
        rhs=scale*f.vec.FV().NumPy()
        errors=checked_errors(values[mask],expect[mask],applied.FV().NumPy(),rhs,mask,1e-10)
        difference=errors['solution_relative']
        residual=errors['true_relative_residual']
        rows.append(dict(maxh=h,case=name,dofs=fes.ndof,coefficient_difference=difference,true_relative_residual=residual,
                         difference_limit=1e-7,residual_limit=1e-10,accepted=difference<=1e-7 and residual<=1e-10))
def compare_nonlinear(path):
    mesh=ng.Mesh(str(a.job/"cube-0.35.vol"))
    fes=ng.HCurl(mesh,order=1,nograds=True,dirichlet=".*")
    u,v=fes.TnT()
    field=ng.curl(u)
    field_squared=field*field
    form=ng.BilinearForm(fes)
    form+=ng.Variation((.5*field_squared+field_squared*field_squared+.5*u*u)*ng.dx)
    f=ng.LinearForm(fes)
    f+=ng.CoefficientFunction((20,0,0))*v*ng.dx
    reference=ng.GridFunction(fes)
    residual=f.vec.CreateVector()
    delta=f.vec.CreateVector()
    mask=np.array(list(fes.FreeDofs()),dtype=bool)
    with ng.TaskManager():
        f.Assemble()
        f.vec.FV().NumPy()[~mask]=0
        rhs_norm=np.linalg.norm(f.vec.FV().NumPy())
        for iteration in range(30):
            form.Apply(reference.vec,residual)
            residual.data-=f.vec
            residual.FV().NumPy()[~mask]=0
            cpu_residual=float(np.linalg.norm(residual.FV().NumPy())/rhs_norm)
            if cpu_residual<=1e-9:
                break
            form.AssembleLinearization(reference.vec)
            inverse=form.mat.Inverse(fes.FreeDofs(),inverse="sparsecholesky")
            delta.data=inverse*residual
            reference.vec.data-=delta
        else:
            raise RuntimeError(f"Python NGSolve Newton failed; residual {cpu_residual}")
        actual=ng.GridFunction(fes)
        actual.vec.FV().NumPy()[:]=json.loads(path.read_text())["solution"]
        form.Apply(actual.vec,residual)
        residual.data-=f.vec
        true_residual=float(np.linalg.norm(residual.FV().NumPy()[mask])/rhs_norm)
        ref=reference.vec.FV().NumPy()
        values=actual.vec.FV().NumPy()
        relative=float(np.linalg.norm(values-ref)/np.linalg.norm(ref))
        curl_error=ng.curl(actual)-ng.curl(reference)
        curl_ref=ng.curl(reference)
        rms=float(np.sqrt(ng.Integrate(curl_error*curl_error,mesh)/ng.Integrate(curl_ref*curl_ref,mesh)))
    return dict(maxh=0.35,cpu_residual=cpu_residual,true_relative_residual=true_residual,coefficient_difference=relative,B_relative_RMS=rms,
                residual_limit=1e-10,difference_limit=1e-7,B_relative_RMS_limit=1e-7,
                accepted=true_residual<=1e-10 and relative<=1e-7 and rms<=1e-7)

if a.stage == "compare" and a.route == "projection":
    mesh=ng.Mesh(str(a.job/"cube-0.5.vol"))
    projection=[]
    with ng.TaskManager():
        for name,space in (("hdiv",ng.HDiv(mesh,order=1)),("hcurl",ng.HCurl(mesh,order=1)),("vectorh1",ng.VectorH1(mesh,order=1))):
            path=a.evidence/f"projection-{name}.json"
            interpolated=ng.GridFunction(space)
            interpolated.Set(ng.CF((ng.x,ng.y,ng.z)))
            reference=interpolated.vec.FV().NumPy()
            actual=np.array(json.loads(path.read_text())["coefficients"])
            error=float(np.linalg.norm(actual-reference)/max(np.linalg.norm(reference),1e-30))
            projection.append(dict(space=name,relative_coefficient_error=error,limit=1e-12,accepted=error<1e-12))
    rows = projection
if a.stage=="prepare":
    rng=np.random.default_rng(20261012)
    xyz=np.full(3,-20.)+rng.uniform(-.2,.2,(256,3))
    q=rng.uniform(.5,1.5,256)
    (a.evidence/"projection-far-cloud.json").write_text(json.dumps(dict(xyz=xyz.tolist(),q=q.tolist()))+"\n",encoding="utf-8")
    sys.exit(0)
if a.route == "ams":
    rows.append(compare_nonlinear(a.evidence / "ams-nonlinear-solution.json"))
expected = {"ams": 5, "projection": 3}[a.route]
passed = len(rows) == expected and all(row["accepted"] for row in rows)
(a.evidence / "oracle.json").write_text(
    json.dumps({"passed": passed, "ngsolve": ng.__version__, "cases": rows}, indent=2) + "\n",
    encoding="utf-8",
)
if not passed:
    sys.exit("Shipped route differs from the independent NGSolve oracle")
