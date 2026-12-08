"""Check that the analytic sphere binding rejects invalid fixture meshes."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from netgen.meshing import Mesh

sys.path.insert(0, str(Path(__file__).parent / "refit_repro"))
from analytic_sphere import bind_unit_sphere


def reject(mesh, diagnostic):
    with TemporaryDirectory() as temporary:
        archive = Path(temporary) / "mesh.vol"
        mesh.Save(str(archive))
        before = archive.read_bytes()
        try:
            bind_unit_sphere(mesh)
        except ValueError as exc:
            assert diagnostic in str(exc), str(exc)
        else:
            raise AssertionError("Invalid sphere fixture was accepted")
        mesh.Save(str(archive))
        assert archive.read_bytes() == before, "Rejected fixture was modified"


reject(Mesh(dim=3), "one surface and one meridian seam")

try:
    from netgen import occ
except ImportError:
    occ = None

if occ is not None:
    with TemporaryDirectory() as temporary:
        archive = Path(temporary) / "sphere.vol"
        for radius in (1, 2):
            solid = occ.Sphere(occ.Pnt(0, 0, 0), radius)
            occ.OCCGeometry(solid).GenerateMesh(maxh=radius * 0.6).Save(str(archive))
            mesh = Mesh(dim=3)
            mesh.Load(str(archive))
            if radius == 1:
                bind_unit_sphere(mesh)
                mesh.Curve(3)
                assert mesh.GetCurveOrder() == 3
            else:
                reject(mesh, "boundary must lie on the unit sphere")
