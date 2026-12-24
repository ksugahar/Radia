"""Typed OpenUSD persistence for observed solver-neutral physical quantities."""
import json
import re
from dataclasses import fields
from pathlib import Path

from pxr import Gf, Plug, Sdf, Usd, UsdGeom

from .._usd import _open_stage

Plug.Registry().RegisterPlugins(str(Path(__file__).with_name("plugInfo.json")))

GROUPS = {"physics": "Fields", "study": "Study", "motor": "Motion", "material": "Materials",
          "source": "Sources", "boundary": "Boundaries", "geometry": "Geometry", "output": "Outputs", "mesh": "MesherProvenance"}
UNITS = {"speed_rad_s": "rad/s", "density": "kg/m^3", "youngs_E": "Pa", "k_thermal": "W/(m*K)",
         "cp": "J/(kg*K)", "electric_potential": "V", "conductivity": "S/m"}


def write_model(path, model):
    """Write a complete ModelIR record to a single USDA layer."""
    from . import IR_VERSION

    path = Path(path)
    if path.suffix.lower() != ".usda":
        raise ValueError("Expected a .usda destination")
    model.validate_source_time_tables()
    for boundary in model.boundary_conditions:
        boundary.validate_surface_radiation()
    model._validate_phasors(require_amplitude=True)
    stage = Usd.Stage.CreateInMemory()
    prim = UsdGeom.Scope.Define(stage, "/Model").GetPrim()
    stage.SetDefaultPrim(prim)
    prim.AddAppliedSchema("ModelNameAPI")
    types = Sdf.ValueTypeNames
    prim.CreateAttribute("model:name", types.String, custom=False).Set(model.name)
    prim.CreateAttribute("model:irVersion", types.String, custom=True).Set(IR_VERSION)
    UsdGeom.SetStageMetersPerUnit(stage, 1.0)
    record = model.to_dict()
    record.pop("name")
    record.pop("open_boundary")
    for key, value in record.items():
        prim.CreateAttribute(f"model:record:{key}", types.String, custom=True).Set(
            json.dumps(value, allow_nan=False, ensure_ascii=True)
        )
    if model.open_boundary is not None:
        write_open_boundary(stage, model.open_boundary)
    path.write_text(stage.GetRootLayer().ExportToString(), encoding="utf-8", newline="\n")


def _stage_version(stage, *, optional=False):
    from . import IR_VERSION

    prim = stage.GetDefaultPrim()
    version_attr = prim.GetAttribute("model:irVersion") if prim else None
    version = version_attr.Get() if version_attr else None
    if not version_attr and optional:
        return None
    # Draft 0.8 used the same wire layout and remains readable.
    major = IR_VERSION.split(".", 1)[0]
    if version != "0.8" and (
        not isinstance(version, str)
        or not re.fullmatch(rf"{major}\.(?:0|[1-9][0-9]*)\.(?:0|[1-9][0-9]*)", version)
    ):
        raise ValueError(f"Unsupported ModelIR version: {version!r}")
    return (0, 8, 0) if version == "0.8" else tuple(map(int, version.split(".")))


def read_model(path):
    """Read a ModelIR record authored by write_model."""
    model, _ = _read_model_with_stage(path)
    return model


def _read_model_with_stage(path):
    from . import ModelIR
    from .names import require_known_names

    stage = _open_stage(path, anonymous=True)
    prim = stage.GetDefaultPrim()
    require_known_names(stage, require_version=True)
    modern = _stage_version(stage) >= (1, 1, 0)
    attribute = prim.GetAttribute("model:name")
    name = attribute.Get() if attribute or not modern else None
    if modern and (not isinstance(name, str) or not name.strip()):
        raise ValueError(f"{prim.GetPath()}: model:name is required")
    record = {"name": name}
    for field in fields(ModelIR):
        attribute = prim.GetAttribute(f"model:record:{field.name}")
        if attribute and attribute.HasAuthoredValueOpinion():
            location = f"{prim.GetPath()}: {attribute.GetName()}"
            value = attribute.Get()
            if not isinstance(value, str):
                raise ValueError(f"{location} must be a JSON string")
            try:
                decoded = json.loads(value)
            except ValueError as exc:
                raise ValueError(f"{location} contains invalid JSON") from exc
            # The record decoder also treats an absent study as the default study.
            if decoded is None and field.default is not None and field.name != "study":
                raise ValueError(f"{location} contains JSON null")
            record[field.name] = decoded
    if modern and (not isinstance(record["name"], str) or not record["name"].strip()):
        raise ValueError(f"{prim.GetPath()}: model:record:name must be a nonempty string")
    try:
        model = ModelIR.from_dict(record)
        if modern:
            model.validate_source_time_tables()
            for boundary in model.boundary_conditions:
                boundary.validate_surface_radiation()
        model._validate_phasors(require_amplitude=modern)
        model.open_boundary = _read_open_boundary(stage)
    except TypeError as exc:
        raise ValueError(f"{prim.GetPath()}: invalid model:record data ({exc})") from exc
    return model, stage


def write_observations(path, observations):
    path = Path(path)
    if path.suffix != ".usda":
        raise ValueError("Expected a .usda destination")
    stage = Usd.Stage.CreateInMemory()
    stage.SetDefaultPrim(UsdGeom.Scope.Define(stage, "/Model").GetPrim())
    UsdGeom.SetStageMetersPerUnit(stage, 1.0)
    types = Sdf.ValueTypeNames
    for name, value in sorted(observations.items()):
        if name == "geometry.boxes":
            for ordinal, box in enumerate(value):
                parent = UsdGeom.Xform.Define(stage, f"/Model/Geometry/Box_{ordinal:04}")
                parent.AddTranslateOp().Set(Gf.Vec3d(*box["origin"]))
                prim = parent.GetPrim()
                prim.CreateAttribute("physical:body", types.String, custom=True).Set(box["name"])
                prim.CreateAttribute("physical:material", types.String, custom=True).Set(box["material"])
                cube = UsdGeom.Cube.Define(stage, f"{parent.GetPath()}/Shape")
                cube.CreateSizeAttr(1.0)
                cube.AddTranslateOp().Set(Gf.Vec3d(*(value / 2 for value in box["size"])))
                cube.AddScaleOp(UsdGeom.XformOp.PrecisionDouble).Set(Gf.Vec3d(*box["size"]))
            continue
        group = GROUPS[name.split(".", 1)[0].split("[", 1)[0]]
        parent = UsdGeom.Scope.Define(stage, f"/Model/{group}")
        prim = UsdGeom.Scope.Define(stage, f"{parent.GetPath()}/q_{name.encode().hex()}").GetPrim()
        prim.AddAppliedSchema("PhysicalQuantityAPI")
        prim.CreateAttribute("physical:quantity", types.String).Set(name)
        prim.CreateAttribute("physical:unit", types.Token).Set(UNITS.get(name.rsplit(".", 1)[-1], "1"))
        if isinstance(value, dict) and set(value) == {"time_s", "weight"}:
            prim.CreateAttribute("physical:time", types.Double).Set(value["time_s"])
            field, value_type, value = "scalar", types.Double, value["weight"]
        elif type(value) is bool:
            field, value_type = "enabled", types.Bool
        elif type(value) in (int, float):
            field, value_type = "scalar", types.Double
        elif isinstance(value, str):
            field, value_type = "classification", types.Token
        elif isinstance(value, list) and all(isinstance(item, str) for item in value):
            field, value_type = "classifications", types.TokenArray
        else:
            raise ValueError(f"Unsupported observation {name!r}")
        prim.CreateAttribute(f"physical:{field}", value_type).Set(value)
    path.write_text(stage.GetRootLayer().ExportToString(), encoding="utf8", newline="\n")


def read_observations(path):
    from .names import require_known_names

    stage = _open_stage(path)
    report = require_known_names(stage)
    annotations = set(report["annotations"])
    if UsdGeom.GetStageMetersPerUnit(stage) != 1:
        raise ValueError("Expected metre coordinates")
    result = {}
    boxes = []
    for prim in stage.Traverse():
        items = {attr.GetName(): attr.Get() for attr in prim.GetAuthoredAttributes()
                 if (str(prim.GetPath()), attr.GetName()) not in annotations}
        if "physical:body" in items:
            shape = stage.GetPrimAtPath(prim.GetPath().AppendChild("Shape"))
            boxes.append({"name": items["physical:body"], "material": items["physical:material"],
                          "origin": list(items["xformOp:translate"]),
                          "size": list(shape.GetAttribute("xformOp:scale").Get())})
            continue
        name = items.pop("physical:quantity", None)
        if name is None:
            continue
        if name in result:
            raise ValueError(f"Duplicate observation {name!r}")
        items.pop("physical:unit")
        if "physical:time" in items:
            result[name] = {"time_s": items["physical:time"], "weight": items["physical:scalar"]}
        else:
            field, = items
            result[name] = list(items[field]) if field == "physical:classifications" else items[field]
    if boxes:
        result["geometry.boxes"] = boxes
    return result


def define_quadratic_mesh(stage, path, points, cells, kind):
    """Author zero-based TET10 (01,12,20,03,13,23) or TRI6 (01,12,20)."""
    corners, mids = {"tet10": (4, 6), "tri6": (3, 3)}[kind]
    cells = [tuple(cell) for cell in cells]
    if any(len(cell) != corners + mids or len(set(cell)) != len(cell)
           or any(index < 0 or index >= len(points) for index in cell) for cell in cells):
        raise ValueError(f"Invalid {kind} connectivity")
    if kind == "tet10":
        mesh = UsdGeom.TetMesh.Define(stage, path)
        mesh.CreateTetVertexIndicesAttr([Gf.Vec4i(*cell[:corners]) for cell in cells])
    else:
        mesh = UsdGeom.Mesh.Define(stage, path)
        mesh.CreateFaceVertexCountsAttr([corners] * len(cells))
        mesh.CreateFaceVertexIndicesAttr([index for cell in cells for index in cell[:corners]])
    mesh.CreatePointsAttr([Gf.Vec3f(*point) for point in points])
    prim = mesh.GetPrim()
    prim.AddAppliedSchema("HigherOrderConnectivityAPI")
    prim.GetAttribute("connectivity:cellKind").Set(kind)
    prim.GetAttribute("connectivity:midEdgePointIndices").Set(
        [index for cell in cells for index in cell[corners:]])
    return mesh


def quadratic_connectivity(prim):
    """Read the corner and mid-edge indices in the declared neutral order."""
    from .names import require_known_names

    require_known_names(prim.GetStage(), applies_transforms=True, applies_imported_states=True)
    kind = prim.GetAttribute("connectivity:cellKind").Get()
    if kind == "tet10":
        corners = UsdGeom.TetMesh(prim).GetTetVertexIndicesAttr().Get()
        width = 6
    elif kind == "tri6":
        mesh = UsdGeom.Mesh(prim)
        indices = mesh.GetFaceVertexIndicesAttr().Get()
        counts = mesh.GetFaceVertexCountsAttr().Get()
        if any(count != 3 for count in counts) or len(indices) != 3 * len(counts):
            raise ValueError("Invalid TRI6 corner connectivity")
        corners = [indices[i:i + 3] for i in range(0, len(indices), 3)]
        width = 3
    else:
        raise ValueError(f"Unknown quadratic topology {kind!r}")
    mids = prim.GetAttribute("connectivity:midEdgePointIndices").Get()
    if len(mids) != width * len(corners):
        raise ValueError("Invalid mid-edge connectivity length")
    return [tuple(cell) + tuple(mids[i * width:(i + 1) * width])
            for i, cell in enumerate(corners)]


_OPEN_BOUNDARY_PATH = "/Model/OpenBoundary"
_OPEN_BOUNDARY_ATTRIBUTES = {
    "method": ("method", "Token"),
    "center": ("center", "Double3"),
    "inner_radius": ("innerRadius", "Double"),
    "outer_radius": ("outerRadius", "Double"),
}
_OPEN_BOUNDARY_RELATIONSHIPS = {
    "air_region": "airRegion",
    "shell_region": "shellRegion",
    "outer_boundary": "outerBoundary",
}


def write_open_boundary(stage, boundary):
    """Author the model's open boundary. Relationship values are USD prim paths."""
    from pxr import Sdf

    prim = stage.DefinePrim(_OPEN_BOUNDARY_PATH, "Scope")
    prim.AddAppliedSchema("OpenBoundaryAPI")
    for field, (name, type_name) in _OPEN_BOUNDARY_ATTRIBUTES.items():
        attribute = prim.CreateAttribute(
            "openBoundary:" + name, getattr(Sdf.ValueTypeNames, type_name), custom=False
        )
        value = getattr(boundary, field)
        if value is None:
            attribute.Clear()
        else:
            attribute.Set(value)
    for field, name in _OPEN_BOUNDARY_RELATIONSHIPS.items():
        value = getattr(boundary, field)
        relationship = prim.CreateRelationship("openBoundary:" + name, custom=False)
        relationship.SetTargets([] if value is None else [Sdf.Path(value)])
    return prim


def read_open_boundary(stage):
    """Read the optional model-level open boundary."""
    from .names import require_known_names

    require_known_names(stage, applies_imported_states=True)
    return _read_open_boundary(stage)


def _read_open_boundary(stage):
    from .open_boundary import OpenBoundary

    prim = stage.GetPrimAtPath(_OPEN_BOUNDARY_PATH)
    if not prim:
        return None
    values = {
        field: prim.GetAttribute("openBoundary:" + name).Get()
        for field, (name, _) in _OPEN_BOUNDARY_ATTRIBUTES.items()
    }
    for field, name in _OPEN_BOUNDARY_RELATIONSHIPS.items():
        targets = prim.GetRelationship("openBoundary:" + name).GetTargets()
        if len(targets) > 1:
            raise ValueError(f"Expected at most one openBoundary:{name} target")
        values[field] = str(targets[0]) if targets else None
    return OpenBoundary(**values)
