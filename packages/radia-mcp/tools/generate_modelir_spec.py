import json
from pathlib import Path
import re
from runpy import run_path

from pxr import Sdf


PACKAGE = Path(__file__).resolve().parents[1]
SCHEMA = PACKAGE / "src/radia_mcp/modelir/schema.usda"
DOCS = PACKAGE / "docs/modelir"


# Explanations for fields whose wire names leave the convention ambiguous.
MEANINGS = {
    "boundary:supports": (
        "Prescribed acoustic pressure uses edges in planar and axisymmetric spaces and faces in 3-D. "
        "From ModelIR 1.1.0 this rule also applies to moving and rotating walls, prescribed velocity "
        "potential, scalar boundary values, and floating temperature."
    ),
    "circuit:kind": "Source model element classification",
    "circuit:region": "Physical region associated with the branch",
    "circuit:source": "Excitation source associated with the branch",
    "circuit:voltage": "Branch voltage description",
    "circuit:timeFunction": "Time function multiplying the source amplitude",
    "circuit:winding": "Winding connected in this branch",
    "winding:sources": "Ordered coil sources carrying the series group current",
    "winding:signs": "Flux linkage signs in source order, defaulting to +1",

    "model:annotationPrefixes": "Optional annotation namespace prefixes declared on the default prim.",
    "physical:quantity": "Identifier of the represented physical observable",
    "physical:unit": "Unit of the associated scalar observation",
    "physical:time": "Observation time",
    "geometry:sourceAsset": "External geometry asset locator",
    "geometry:sourceSha256": "Hexadecimal SHA-256 digest of the original geometry bytes",
    "geometry:sourceMetersPerUnit": "Metres per coordinate unit in the source asset",
    "geometry:body": "Geometry body associated with the selected mesh entities",
    "geometry:mesh": "Mesh containing the selected entities",
    "geometry:elementIndices": "Zero-based positions in the mesh artifact element list of the specified kind for mesh_cells",
    "geometry:sourceBodyKey": "Source identifier preserving the body association through conversion",
    "region:supports": "Geometric selections defining the physical region",
    "region:material": "Constitutive data assigned to the region",
    "region:coordinateSystem": "Frame for anisotropic material data, and for generated geometry and reference bounds when uniform",
    "region:generatedShape": "Generated region shape (box, sphere, cylinder, or a selection of mesh cells)",
    "magnetic:bhCurve": "Constitutive table relating field strength H to flux density B",
    "bh:fieldStrengths": "H sample coordinates paired by index with flux densities",
    "bh:fluxDensities": "B samples paired by index with field strengths",
    "bh:interpolation": "Evaluation policy between tabulated samples",
    "boundary:stageActivation": "Boundary state at each load stage",
    "study:loadStepTimes": "Optional end times of the ordered load stages",
    "function:abscissa": "Time (default) or dimensionless load-stage position",
    "function:times": "Time samples or dimensionless positions, as defined by function:abscissa",
    "boundary:heatTransferCoefficientTable": "Surface-temperature table of film coefficients",
    "bh:extrapolation": "Upper-end B-H evaluation policy; missing means unknown",
    "magnet:remanentFluxDensityNorm": "Magnitude of remanent flux density",
    "magnet:recoilRelativePermeability": "Relative permeability of the magnet on its recoil line",
    "source:field": "Physical field equation receiving the excitation",
    "source:supports": "Geometric entities on which the excitation acts",
    "source:timeFunction": "Time dependence associated with the source",
    "coil:turnCount": "Number of turns represented by the winding",
    "coil:current": "Current carried by the excitation",
    "coil:phase": "Phase in rad of the real cosine winding excitation. Positive phase leads.",
    "study:phasorAmplitude": "Current and current density amplitude convention: peak or rms.",
    "study:phasorTimeConvention": "Complex data time convention: exp(+jwt) or exp(-jwt). Required for stored complex data and for laws that depend on the convention.",
    "coil:azimuthalSense": "Sign of azimuthal circulation in the coil frame",
    "coil:windingDirection": "Vector identifying the winding direction",
    "distributedSource:currentDensity": "Electric current per cross-sectional area",
    "distributedSource:volumetricHeating": "Heat input per unit volume",
    "distributedSource:bodyForceDensity": "Force vector per unit volume",
    "openBoundary:method": "Exterior-domain mapping selected for the analysis",
    "openBoundary:center": "World-space centre of the open-boundary sphere",
    "openBoundary:innerRadius": "Radius enclosing the bounded physical domain",
    "openBoundary:outerRadius": "Radius of the exterior surface of the transformed shell",
    "openBoundary:airRegion": "Physical air region inside the interface",
    "openBoundary:shellRegion": "Region representing the transformed exterior",
    "openBoundary:outerBoundary": "Selection identifying the exterior boundary",
}

PRESENCE = {
    "coreLoss:frequencies": "Required with CoreLossTableAPI",
    "coreLoss:rowCounts": "Required with CoreLossTableAPI",
    "coreLoss:fluxDensities": "Required with CoreLossTableAPI",
    "coreLoss:lossDensities": "Required with CoreLossTableAPI",
    "coreLoss:interpolation": "Required with CoreLossTableAPI",
    "coreLoss:extrapolation": "Required with CoreLossTableAPI",
    "coreLoss:content": "Required with CoreLossTableAPI",

    "coupling:quantity": "Required with CouplingAPI from 1.1.0",
    "coupling:sourceField": "Required with CouplingAPI from 1.1.0",
    "coupling:targetField": "Required with CouplingAPI from 1.1.0",
    "coupling:referenceTemperature": "Required for thermoelastic_damping",
    "field:scalarQuantity": "Required for scalar_transport",
    "material:scalarDiffusivity": "Required on scalar transport materials",
    "boundary:scalarValue": "Required for prescribed_scalar",
    "field:turbulentSchmidtNumber": "Optional with turbulent advection",

    "boundary:velocityPotential": "Required for prescribed_velocity_potential",
    "boundary:wallVelocity": "Required for moving_wall",
    "boundary:wallAngularVelocity": "Required for rotating_wall",
    "field:referenceDensity": "Required with buoyancy",
    "field:referenceTemperature": "Required for thermal Boussinesq term",
    "field:referencePressure": "Required for ideal-gas flow",
    "material:molarMass": "Required for ideal_gas",
    "material:volumetricThermalExpansionCoefficient": "Required for thermal Boussinesq term",

    "table:temperatureMeaning": "Required for a film coefficient table",
    "boundary:pointLoad": "Required for point_load",
    "boundary:pointLoadBasis": "Required for point_load",
    "boundary:pointCharge": "Required for point_charge",
    "field:appliedFieldQuantity": "Paired with appliedFieldValue",
    "field:appliedFieldValue": "Paired with appliedFieldQuantity",

    "region:generatedShape": "Required for automatic extent",
    "region:generatedCenter": "Required with computed sphere",
    "region:generatedRadius": "Required with computed sphere",
    "region:generatedBoundsMin": "Required with computed box",
    "region:generatedBoundsMax": "Required with computed box",
    "region:generatedReferenceParts": "Required with a scale rule",
    "region:generatedScaleRule": "Required for rule-based extent",
    "region:generatedCenterRule": "Required with a scale rule",
    "region:generatedScale": "Required with a scale rule",
    "region:generatedAxis": "Required for directional box",
    "region:generatedBackScale": "Required for directional box",
    "region:generatedReferenceLength": "Optional for cube and directional box rules",
    "region:generatedReferenceRadius": "Optional for sphere rule",
    "region:generatedCutBoundaries": "Optional for automatic extent",
    "importedState:study": "Required",
    "importedState:quantity": "Required",
    "importedState:role": "Required",
    "importedState:field": "Required for load or initial value",
    "importedState:regions": "Exclusive with supports",
    "importedState:supports": "Exclusive with regions",
    "importedState:location": "Required with values",
    "importedState:values": "Exclusive with sourceStudy",
    "importedState:valuesSha256": "Required with values",
    "importedState:valuesMeshSha256": "Required with values",
    "importedState:sourceStudy": "Exclusive with values",
    "importedState:sourceTime": "Required for transient source study",
    "field:defaultBoundaryCondition": "Optional, exclusive with default token",
    "boundary:asymptoticOrder": "Required only for asymptotic_open",
    "magnet:directionAxisOrigin": "Required for cylindrical_components only",
    "magnet:directionAxis": "Required for cylindrical_components only",
    "magnet:directionCoefficients": "Required for cylindrical_components only",
    "plastic:law": "Required with PlasticMaterialAPI",
    "plastic:yieldFunction": "Required with PlasticMaterialAPI",
    "plastic:initialYieldStress": "Required with PlasticMaterialAPI",
    "plastic:isotropicHardeningModulus": "Required with PlasticMaterialAPI",
    "plastic:stressStrainMeasure": "Required with PlasticMaterialAPI",
    "boundary:acousticPressureAmplitude": "Required for prescribed_acoustic_pressure",
    "boundary:acousticPressurePhase": "Required for prescribed_acoustic_pressure",
    "boundary:electrodeKineticsLaw": "Required for electrode_kinetics",
    "boundary:electrodeExchangeCurrentDensity": "Required for Tafel branches only",
    "boundary:electrodeTafelSlope": "Required for Tafel branches only",
    "boundary:electrodeOverpotentialOffset": "Required for linear branches only",
    "boundary:electrodeArealResistance": "Required for linear branches only",
    "boundary:electrodeEquilibriumPotential": "Required for electrode_kinetics",
    "boundary:asymptoticOrigin": "Required only for asymptotic_open",
}

UNIT_OVERRIDES = {"physical:time": "s"}


def schema_prims():
    layer = Sdf.Layer.FindOrOpen(str(SCHEMA))
    return layer, [prim for prim in layer.rootPrims if prim.specifier == Sdf.SpecifierClass]


def schema_fields(prims):
    return "".join(f"{prim.name}.{prop.name}\n" for prim in prims for prop in prim.properties)


def standard_forms_chapter():
    """Render the catalogue verbatim where it gives mathematical expressions."""
    catalogue = json.loads(SCHEMA.with_name("standard_forms.json").read_text(encoding="utf-8"))
    lines = ["", catalogue["space"], "", catalogue["interfaces"], "",
             catalogue["integral_constraints"], "",
             "Here n is the outward unit normal and x is the position in metres.",
             "For a vector u, grad(u)[i,j] is the derivative of u[i] in direction j.",
             "Divergence contracts the last index. The product * requires a scalar operand.", "",
             "A quadrature word applies to the stated part of the weak integrand, within the scope of that word.",
             "A term without a word has no authored rule, and the reader states its own.", "",
             "Constants used by the coefficient relations. A reader using other values states them.", ""]
    lines.extend(f"- `{symbol} = {constant['value']}` {constant['unit']}"
                 for symbol, constant in catalogue["constants"].items())
    lines.append("")
    for name, form in catalogue["forms"].items():
        formulations = ", ".join(f"`{item}`" for item in form["formulations"])
        studies = ", ".join(f"`{item}`" for item in form["study_kinds"])
        lines.extend([f"### {name}", "", f"Formulations {formulations}. Studies {studies}.",
                      f"Unknown `{form['unknown']}` and test `{form['test']}` have rank {form['rank']}."])
        for attribute, tokens in form.get("selectors", {}).items():
            lines.append(f"Selection requires `{attribute} = {', '.join(tokens)}`.")
        lines.extend(["", "| Coefficient | Rank | Unit | Meaning | Attributes | Relation |",
                      "|---|---|---|---|---|---|"])
        for symbol, coefficient in form["coefficients"].items():
            attrs = ", ".join(f"`{attr}`" for attr in coefficient["attributes"]) or "—"
            relation = f"`{coefficient['relation']}`" if "relation" in coefficient else "—"
            lines.append(
                f"| `{symbol}` | {coefficient['rank']} | {coefficient['unit']} | "
                f"{coefficient['meaning']} | {attrs} | {relation} |"
            )
        lines.append("")
        for symbol, expression in form["definitions"]:
            lines.append(f"- `{symbol} = {expression}`")
        lines.extend(["", "| Term | Domain | Strong | Weak | Flux | Conormal | Closes | Selection |",
                      "|---|---|---|---|---|---|---|---|"])
        for term in form["terms"]:
            expressions = [f"`{term[key]}`" if term[key] else "—"
                           for key in ("strong", "weak", "flux", "conormal")]
            closes = ", ".join(f"`{item}`" for item in term["closes"]) or "—"
            words = ", ".join(f"`{key} = {token}`" for key, tokens in term["words"].items()
                              for token in tokens) or "—"
            cells = [f"`{term['name']}`", term["domain"], *expressions, closes, words]
            lines.append("| " + " | ".join(cells) + " |")
        parts = [(term["name"], part) for term in form["terms"] for part in term["quadrature"]]
        if parts:
            lines.extend(["", "| Term | Quadrature word | Integrand |", "|---|---|---|"])
            lines.extend(f"| `{name}` | `{part['attribute']}` | `{part['integrand']}` |"
                         for name, part in parts)
        if form["constraints"]:
            lines.extend(["", "| Constraint | Selection | Equal over the support | Integral over the support | Value | Meaning |",
                          "|---|---|---|---|---|---|"])
        for item in form["constraints"]:
            words = ", ".join(f"`{key} = {token}`" for key, tokens in item["words"].items()
                              for token in tokens)
            lines.append(f"| `{item['name']}` | {words} | `{item['equal']}` | `{item['total']}` | "
                         f"`{item['value']}` | {item['meaning']} |")
        lines.extend(["", *(f"- {note}" for note in form["notes"]), ""])
    return lines


def render():
    _layer, prims = schema_prims()
    lines = [(DOCS / "spec-v1-intro.md").read_text(encoding="utf-8").rstrip()]
    lines.extend(standard_forms_chapter())
    lines.extend(["", "## Typed USD schema", "",
                  "Generated from `schema.usda`. Required fields are conditional on the solve profile.",
                  "A dash in the unit column indicates a nonphysical property or a unit",
                  "determined by the accompanying quantity or unit field. Typed APIs are",
                  "available to USD consumers. The solve reader uses the record profile",
                  "above and reads the typed OpenBoundaryAPI block.", ""])
    for prim in prims:
        lines.extend([f"### {prim.name}", ""])
        if prim.name == "FieldAPI":
            vocabulary = run_path(str(SCHEMA.with_name("materials.py")))["FORMULATIONS_BY_PHYSICS"]
            lines.extend(["| Physics | USD formulation | Accepted aliases |",
                          "|---|---|---|"])
            for physics, (canonical, *aliases) in vocabulary.items():
                alias_text = ", ".join(f"`{alias}`" for alias in aliases) or "—"
                lines.append(f"| {physics.capitalize()} | `{canonical}` | {alias_text} |")
            lines.append("")
        lines.extend([
                      "| Field | USD type | Unit | Presence | Solve reader | Allowed tokens | Meaning |",
                      "|---|---|---|---|---|---|---|"])
        for prop in prim.properties:
            kind = str(prop.typeName) if isinstance(prop, Sdf.AttributeSpec) else "relationship"
            tokens = prop.GetInfo("allowedTokens") if prop.HasInfo("allowedTokens") else []
            name = prop.name.split(":")[-1]
            label = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", " ", name).replace("_", " ")
            meaning = prop.documentation or (
                f"USD target paths for {label}" if kind == "relationship" else label.capitalize()
            )
            meaning = MEANINGS.get(prop.name, meaning)
            presence, reader = PRESENCE.get(prop.name, "Optional"), "—"
            if prim.name == "OpenBoundaryAPI":
                reader = "All record routes"
                presence = {
                    "method": "Required with block",
                    "center": "Required with block",
                    "innerRadius": "Required with block",
                    "outerRadius": "Required for shell transform",
                }.get(name, "Optional")
            elif prim.name == "ImportedStateAPI":
                reader = "Refuses stage"
            elif prop.name == "model:name":
                presence, reader = "Required on record", "All record routes"
            if prop.name == "geometry:sourceFormat":
                meaning = "Interchange format of the source asset: text transmit (.x_t) or STEP"
            unit = prop.customData.get("unit", UNIT_OVERRIDES.get(prop.name, "—"))
            cells = [f"`{prop.name}`", kind, unit, presence, reader,
                     ", ".join(f"`{token}`" for token in tokens) or "—", meaning]
            lines.append("| " + " | ".join(str(cell).replace("|", r"\|").replace("\n", " ")
                                           for cell in cells) + " |")
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    (DOCS / "spec-v1.md").write_text(render(), encoding="utf-8", newline="\n")
    _, prims = schema_prims()
    fields = DOCS / "fields-v1.txt"
    field_text = schema_fields(prims)
    if fields.read_text(encoding="utf-8") != field_text:
        fields.write_text(field_text, encoding="utf-8", newline="\n")
