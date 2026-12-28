# SPDX-License-Identifier: LGPL-2.1-only
# Convert the current headless Cubit model into an in-memory Netgen mesh.
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
from hashlib import file_digest, sha256
from importlib.metadata import PackageNotFoundError, version
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from math import dist, isfinite

from netgen import meshing as ng
from netgen.meshing import AttachCallbackGeometry, SetCurveSegmentParameters

from ._cubit_periodic import PeriodicIdentification, apply_periodic, kelvin_contract


@dataclass
class LiveModel:
    fingerprint: tuple
    attach: object
    triangles: tuple = ((), ())
    failed: bool = False


_live_meshes = {}
_CELL_VERTICES = {"tet": 4, "hex": 8, "wedge": 6, "pyramid": 5}


def _remember_live_mesh(mesh, state):
    from ._radia_pybind import _cubit_mesh_identity

    # NGSolve may own the native mesh after its original wrapper is collected.
    for address, (alive, _) in tuple(_live_meshes.items()):
        if not alive():
            del _live_meshes[address]
    address, alive = _cubit_mesh_identity(mesh)
    _live_meshes[address] = alive, state


def _live_state(mesh):
    from ._radia_pybind import _cubit_mesh_identity

    address, _ = _cubit_mesh_identity(mesh)
    entry = _live_meshes.get(address)
    if entry is not None:
        alive, state = entry
        if alive():
            return state
        # The allocator can reuse an address after the original mesh dies.
        del _live_meshes[address]


def _current_cubit():
    try:
        return sys.modules["cubit"]
    except KeyError as error:
        raise RuntimeError("Initialize Cubit headlessly in external Python before conversion") from error


def _validate_order(order):
    if int(order) != order or not 1 <= order <= 5:
        raise ValueError(f"Curve order must be an integer from 1 to 5, got {order}")
    return int(order)


def _validate_refit(order, refit):
    if refit is not None and type(refit) is not bool:
        raise ValueError("refit must be True or False")
    if order >= 3 and refit is None:
        raise ValueError("Curve order 3 or higher requires explicit refit=True or refit=False")
    if order <= 2 and refit is True:
        raise ValueError("refit=True requires curve order 3 or higher")
    return refit is True


def _fingerprint(cubit):
    nodes = tuple((i, tuple(cubit.get_nodal_coordinates(i)))
                  for i in cubit.parse_cubit_list("node", "all"))
    elements = tuple((kind, i, tuple(cubit.get_connectivity(kind, i)))
                     for kind in ("tet", "hex", "wedge", "pyramid", "tri", "face", "edge")
                     for i in cubit.get_entities(kind))
    geometry = (
        tuple((i, cubit.get_entity_name("volume", i), cubit.get_volume_volume(i))
              for i in cubit.get_entities("volume")),
        tuple((i, cubit.get_entity_name("surface", i), cubit.get_surface_area(i),
               tuple(cubit.get_surface_normal(i))) for i in cubit.get_entities("surface")),
        tuple((i, cubit.get_curve_length(i), cubit.curve(i).start_param(),
               cubit.curve(i).end_param()) for i in cubit.get_entities("curve")),
        tuple((i, tuple(cubit.get_center_point("vertex", i)))
              for i in cubit.get_entities("vertex")),
    )
    groups = tuple(
        (kind, group, cubit.get_exodus_entity_name(kind, group),
         tuple((element, tuple(Query(cubit, element, f"in {kind} {group}")))
               for element in kinds))
        for kind, kinds in (("block", tuple(_CELL_VERTICES)), ("sideset", ("tri", "face", "edge")),
                            ("nodeset", ("node",)))
        for group in cubit.parse_cubit_list(kind, "all")
    )
    return nodes, elements, geometry, groups


def _curve(mesh, order, attach, *, refit):
    attach(mesh, order)
    mesh.Curve(order)
    if refit:
        return mesh.GeometricRefit()
    return {}


def Curve(mesh, order, *, refit=None):
    order = _validate_order(order)
    refit = _validate_refit(order, refit)
    state = _live_state(mesh)
    if state is None or state.failed:
        raise RuntimeError("A live, usable Cubit mesh is required; build the mesh again")
    if _fingerprint(_current_cubit()) != state.fingerprint:
        raise RuntimeError("The Cubit model changed; build the mesh again")
    try:
        _curve(mesh, order, state.attach, refit=refit)
        if state.triangles[0] and order > 1:
            mesh.CopyPeriodicCurvature(*state.triangles)
    except Exception:
        state.failed = True
        raise


def IsLive(mesh):
    return (state := _live_state(mesh)) is not None and not state.failed


def Build(order=2, periodic=None, kelvin_translation=None, kelvin_match=None, *, refit=None):
    return BuildWithMetadata(order, periodic, kelvin_translation, kelvin_match, refit=refit)[0]


def _digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _converter_identity():
    source = Path(__file__).resolve()
    root = source.parents[2]
    try:
        radia_version = version("radia")
    except PackageNotFoundError:
        radia_version = sys.modules[__package__].__version__
    commit = None
    if (root / ".git").exists() and source.is_relative_to(root / "src"):
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True, timeout=15
        ).strip()
    return {"version": radia_version, "git_sha": commit}


def Save(cub5, output, order=2, periodic=None, kelvin_translation=None, kelvin_match=None, *, refit=None):
    """Open a saved Cubit model and write its VOL and provenance JSON.

    The source is opened afresh in the initialized headless Cubit session.
    The destination and its companion must be unused. Returns the companion.
    """
    order = _validate_order(order)
    refit = _validate_refit(order, refit)
    source, output = Path(cub5).resolve(), Path(output).resolve()
    if source.suffix.lower() != ".cub5" or output.suffix.lower() != ".vol":
        raise ValueError("Expected a .cub5 source and .vol destination")
    if any(character in source.as_posix() for character in '"\r\n'):
        raise ValueError("Cubit source path contains a quote or newline")
    companion = Path(str(output) + ".json")
    for path in (output, companion):
        if os.path.lexists(path):
            raise FileExistsError(path)
    cubit = _current_cubit()
    source_digest = _digest(source)
    started = perf_counter()
    if not cubit.cmd(f'open "{source.as_posix()}"'):
        raise RuntimeError(f"Cubit could not open {source}")
    journal = cubit.get_cubfile_journal()
    # Cubit exposes undecodable journal bytes through surrogateescape.
    journal_hash = sha256("\n".join(journal).encode("utf-8", "surrogateescape")).hexdigest() if journal else None
    mesh, record = BuildWithMetadata(order, periodic, kelvin_translation, kelvin_match, refit=refit)
    order = record["order"]
    with TemporaryDirectory(prefix=".cubit-vol-", dir=output.parent) as folder:
        staged_vol = Path(folder) / output.name
        staged_json = Path(folder) / companion.name
        mesh.Save(str(staged_vol))
        if _digest(source) != source_digest:
            raise RuntimeError(f"Cubit source changed during conversion: {source}")
        record["export_time_s"] = round(perf_counter() - started, 3)
        record["provenance"] = {
            "schema": "radia.cubit-vol.v1",
            "cub5_sha256": source_digest,
            "journal_commands_sha256": journal_hash,
            "cubit_version": str(cubit.get_version()),
            "platform": {"os": platform.system(), "machine": platform.machine()},
            "python_version": platform.python_version(),
            "converter": _converter_identity(),
            "fork": {name: version(name) for name in ("netgen-mesher-radia", "ngsolve-radia")},
            "options": {
                "order": order, "refit": refit,
                "periodic": asdict(periodic) if periodic else None,
                "kelvin_translation": kelvin_translation, "kelvin_match": kelvin_match,
            },
            "vol_sha256": _digest(staged_vol),
        }
        # Round trip tuples through JSON so callers and the companion agree.
        contents = json.dumps(record, allow_nan=False)
        staged_json.write_text(contents + "\n", encoding="utf-8", newline="\n")
        os.link(staged_vol, output)
        try:
            os.link(staged_json, companion)
        except BaseException:
            if output.is_file() and os.path.samefile(staged_vol, output):
                output.unlink()
            raise
    return json.loads(contents)



def Query(cubit, kind, expression):
    try:
        return cubit.parse_cubit_list(kind, expression)
    except SyntaxError:
        # Cubit raises for valid empty relationships.
        if expression.startswith(("in surface ", "in curve ", "in nodeset ", "in sideset ", "in block ")):
            return ()
        raise


def _measure_periods(sid, surface):
    ranges = (surface.get_param_range_U(), surface.get_param_range_V())
    periods, diagnostics = [], []
    for axis in range(2):
        low, high = ranges[axis]
        other_low, other_high = ranges[1-axis]
        distances = []
        for fraction in (0.25, 0.5, 0.75):
            other = other_low + fraction * (other_high - other_low)
            p1, p2 = ((low, other), (high, other)) if axis == 0 else ((other, low), (other, high))
            distances.append(dist(surface.position_from_u_v(*p1), surface.position_from_u_v(*p2)))
        # Existing scale in the converter's exact sphere fixture check.
        cases = [gap <= 1e-8 for gap in distances]
        if any(cases) and not all(cases):
            raise RuntimeError(f"Ambiguous parameter seam on surface {sid} axis {axis}: {distances}")
        periods.append(high-low if all(cases) else 0.)
        diagnostics.append(distances)
    # Trimmed faces can close in one parameter even when Cubit's entity-level
    # periodicity flag is false. The callback needs the parameter seam.
    return tuple(periods), diagnostics


def Unwrap(value, reference, period):
    return value + period * round((reference-value)/period) if period else value


def BuildWithMetadata(order, periodic=None, kelvin_translation=None, kelvin_match=None, *, refit=None):
    order = _validate_order(order)
    refit = _validate_refit(order, refit)
    cubit = _current_cubit()
    if not cubit.get_entities("volume") or not cubit.get_entities("surface"):
        raise ValueError("Cubit mesh conversion requires volume and surface geometry")
    if (kelvin_translation is None) != (kelvin_match is None) or periodic and kelvin_translation is not None:
        raise ValueError("Provide exactly one complete periodic contract")
    calls = Counter()
    xyz = {node: tuple(cubit.get_nodal_coordinates(node)) for node in Query(cubit, "node", "all")}
    blocks = [(b, cubit.get_block_name(b) or f"volume_{b}") for b in Query(cubit, "block", "all")]
    volumes = {}
    cells = []
    element_ids = {kind: set() for kind in _CELL_VERTICES}
    for domain,(block,_) in enumerate(blocks,1):
        for volume in cubit.get_block_volumes(block):
            if volume in volumes:
                raise ValueError(f"Cubit volume {volume} belongs to multiple blocks")
            volumes[volume] = domain
        for kind, count in _CELL_VERTICES.items():
            for element in Query(cubit, kind, f"in block {block}"):
                if element in element_ids[kind]:
                    raise ValueError(f"Duplicate {kind} {element} across blocks")
                element_ids[kind].add(element)
                connectivity = cubit.get_connectivity(kind,element)
                if len(connectivity) != count:
                    raise ValueError(f"Unsupported connectivity for {kind} {element}")
                cells.append((domain,connectivity))
    if not cells or any(len(ids) != getattr(cubit, f"get_{kind}_count")()
                        for kind, ids in element_ids.items()):
        raise ValueError("All supported volume elements need a block assignment")
    surfaces = []
    for sid in cubit.get_entities("surface"):
        domains = []
        for volume in cubit.get_relatives("surface", sid, "volume"):
            if volume not in volumes:
                raise ValueError(
                    f"Surface {sid} bounds Cubit volume {volume}, which is in no block. "
                    "Assign the CAD volume with `block N add volume V`."
                )
            domains.append(volumes[volume])
        faces = [cubit.get_connectivity(kind, elem) for kind in ("tri", "face")
                 for elem in Query(cubit, kind, f"in surface {sid}")
                 if len(cubit.get_connectivity(kind, elem)) == (3 if kind == "tri" else 4)]
        surfaces.append((sid, cubit.surface(sid), cubit.get_entity_name("surface", sid), domains, faces))
    sides = {sid: cubit.get_exodus_entity_name("sideset", group)
             for group in Query(cubit, "sideset","all") for sid in cubit.get_sideset_surfaces(group)}
    nodesets = [(cubit.get_exodus_entity_name("nodeset", group), cubit.get_nodeset_nodes_inclusive(group))
                for group in Query(cubit, "nodeset","all")]
    curve_labels = {cid: cubit.get_exodus_entity_name("sideset", group)
                    for group in Query(cubit, "sideset","all") for cid in cubit.get_sideset_curves(group)}
    curves = [(cid, cubit.curve(cid), Query(cubit, "surface", f"in curve {cid}"),
               [cubit.get_connectivity("edge",eid) for eid in Query(cubit, "edge",f"in curve {cid}")])
              for cid in cubit.get_entities("curve")]
    mesh = ng.Mesh(dim=3)
    # MeshExport emits nodes by first encounter in volume connectivity.
    order_nodes = dict.fromkeys(node for _,nodes in cells for node in nodes)
    order_nodes.update(dict.fromkeys(xyz))
    point = {node: mesh.Add(ng.MeshPoint(ng.Pnt(*xyz[node]))) for node in order_nodes}
    for idx,(_,name) in enumerate(blocks,1):
        mesh.SetMaterial(idx,name)
    for domain,nodes in cells:
        mesh.Add(ng.Element3D(domain,[point[n] for n in nodes]))
    by_index, by_id, hints = {}, {}, {}
    boundaries = defaultdict(float)
    for sid,surface,name,domains,faces in surfaces:
        if not faces:
            continue
        if len(domains) == 2 and domains[0] == domains[1]:
            generated = {f"Surface {sid}", f"Surface_{sid}", f"surface_{sid}"}
            if sid in sides or name and name not in generated:
                raise ValueError(f"Same-material internal Cubit surface {sid} has an explicit label")
            continue
        if len(domains) not in (1, 2):
            raise ValueError(f"Cubit surface {sid} has an unsupported domain adjacency")
        index = len(by_index)+1
        mesh.Add(ng.FaceDescriptor(index,domains[0],domains[1] if len(domains)==2 else 0,index))
        label = sides.get(sid,name).replace(" ","_")
        mesh.SetBCName(index-1,label)
        boundaries[label] += cubit.get_surface_area(sid)
        if order >= 3:
            from ._cubit_evaluator import SurfaceProperties
            u_period, v_period, _ = SurfaceProperties(sid)
            periods = (u_period, v_period)
        else:
            periods, _ = _measure_periods(sid, surface)
        by_index[index] = (surface,periods)
        by_id[sid] = index
        uv = {n:surface.u_v_from_position(xyz[n]) for n in dict.fromkeys(n for face in faces for n in face)}
        hints[sid] = [(*xyz[n], *uv[n]) for n in uv]
        for face in faces:
            uvs = [tuple(Unwrap(v,ref,p) for v,ref,p in zip(uv[node],uv[face[0]],periods))
                   for node in face]
            mesh.Add(ng.Element2D(index,[point[n] for n in face],uvs))
    face_owner = {index: sid for sid, index in by_id.items()}
    edges, edge_contract = {}, {}
    edge_periods = {}
    segment_index = 0
    for cid,curve,parents,segments in curves:
        parents = [sid for sid in parents if sid in by_id]
        if len(parents) < 2:
            continue
        face1, face2 = (by_id[s] for s in parents[:2])
        index = len(edges)+1
        edge = ng.EdgeDescriptor()
        edge.edgenr = index
        edge.surfnr = (face1,face2)
        edge.fdindex = face2
        assert mesh.Add(edge) == index
        if cid in curve_labels:
            mesh.SetCD2Name(index,curve_labels[cid])
        edges[index] = curve
        edge_contract[index] = (cid, face1, face2)
        if order == 2 and curve.is_periodic():
            # A trimmed arc can lie on a periodic CAD curve. Only a closed
            # edge spans a full period in Cubit's start/end parameter range.
            closed = len(set(cubit.get_relatives("curve", cid, "vertex"))) <= 1
            edge_periods[index] = curve.end_param() - curve.start_param() if closed else 0.0
        for segment in segments:
            mesh.Add(ng.Element1D([point[n] for n in segment],index=index))
            length = curve.length()
            if length <= 0.0:
                raise RuntimeError(f"Cubit curve {cid} has nonpositive length")
            arc_lengths = [curve.length_from_u(curve.start_param(), curve.u_from_position(xyz[n]))/length
                           for n in segment]
            SetCurveSegmentParameters(mesh, segment_index, arc_lengths)
            segment_index += 1
    for name,nodes in nodesets:
        if nodes:
            idx = mesh.AddRegion(name,0)
            for node in nodes:
                mesh.Add(ng.Element0D(point[node],idx))
    mesh.Update()

    def project_cad(index, location):
        calls["surface_cad"] += 1
        surface,periods = by_index[index]
        projected = location if surface.is_planar() else tuple(surface.closest_point_trimmed(location))
        return projected, surface.u_v_from_position(projected)

    def project(index,x,y,z,u,v,hint):
        calls["surface"] += 1
        projected, params = project_cad(index, (x,y,z))
        periods = by_index[index][1]
        if hint:
            params = tuple(Unwrap(w,ref,p) for w,ref,p in zip(params,(u,v),periods))
        return (*projected,*params)

    def normal(index,*location):
        calls["normal"] += 1
        surface = by_index[index][0]
        return tuple(surface.normal_at(location))

    def edge_project(index, face1, face2, *location):
        calls["edge"] += 1
        return tuple(edges[index].closest_point_trimmed(location))

    def tangent(index, face1, face2, *location):
        calls["tangent"] += 1
        return tuple(edges[index].tangent(location))

    def between(index,face1,face2,x1,y1,z1,x2,y2,z2,fraction):
        calls["between"] += 1
        curve = edges[index]
        a,b = (x1,y1,z1),(x2,y2,z2)
        mid = tuple(x + fraction*(y-x) for x,y in zip(a,b))
        p = tuple(curve.closest_point_trimmed(mid))
        period = edge_periods.get(index, 0.0)
        u1 = curve.u_from_position(a)
        u2 = Unwrap(curve.u_from_position(b),u1,period)
        expected = u1 + fraction*(u2-u1)
        candidate = Unwrap(curve.u_from_position(p),expected,period)
        chord = dist(a,b)
        endpoint_tol = 1e-8*chord+1e-15
        if min(u1,u2)-0.01*abs(u2-u1) <= candidate <= max(u1,u2)+0.01*abs(u2-u1):
            if not (1e-8 < fraction < 1-1e-8 and min(dist(a,p),dist(b,p)) <= endpoint_tol):
                return p
        p = curve.position_from_u(expected) if index in edge_periods else curve.point_from_arc_length(
            u1,fraction*curve.length_from_u(u1,u2))
        if not all(map(isfinite,p)) or dist(p,mid)>chord:
            raise RuntimeError(f"Curve interpolation exceeds native chord limit on {index}")
        return tuple(p)

    def attach(target, degree):
        if degree >= 3:
            from ._cubit_evaluator import MakeEvaluator
            evaluator = MakeEvaluator({idx: sid for sid,idx in by_id.items()}, edge_contract, hints)
            AttachCallbackGeometry(target,len(by_index),evaluator)
        else:
            AttachCallbackGeometry(target,len(by_index),project,normal,tangent,edge_project,between)

    refit_report = _curve(mesh, order, attach, refit=refit)
    metadata = dict(export_passed=True, n_elements=len(mesh.Elements3D()),
                    n_points=len(xyz), order=order, boundaries=dict(boundaries),
                    curving=dict(refit=refit_report))
    materials = defaultdict(float)
    for volume, domain in volumes.items():
        materials[blocks[domain-1][1]] += cubit.get_volume_volume(volume)
    metadata["materials"] = dict(materials)
    metadata["mesh_only_materials"] = sorted({name for _,name in blocks} - materials.keys())
    metadata["edges"] = {f"curve_{cid}": cubit.get_curve_length(cid) for cid, *_ in curves}
    # Same-material partition surfaces are absent from the boundary topology.
    # Retain the full CAD inventory, plus the expected mesh region per curve.
    metadata["edge_regions"] = {f"curve_{cid}": index for index, (cid, _, _) in edge_contract.items()}
    if kelvin_translation is not None:
        periodic = kelvin_contract(mesh, kelvin_translation, kelvin_match)
    elif periodic is None and {"kelvin_int", "kelvin_ext"} & boundaries.keys():
        raise RuntimeError("Kelvin boundaries require the Kelvin offset and matching distance")
    triangles = ((), ())
    if periodic:
        triangles, metadata["periodic_identification"] = apply_periodic(
            mesh, periodic, face_owner)
    _remember_live_mesh(mesh, LiveModel(_fingerprint(cubit), attach, triangles))
    return mesh, metadata
