from pathlib import Path
import re

from pxr import Sdf


PACKAGE = Path(__file__).resolve().parents[1]
SCHEMA = PACKAGE / "src/radia_mcp/modelir/schema.usda"
DOCS = PACKAGE / "docs/modelir"


def schema_prims():
    layer = Sdf.Layer.FindOrOpen(str(SCHEMA))
    return layer, [prim for prim in layer.rootPrims if prim.specifier == Sdf.SpecifierClass]


def schema_fields(prims):
    return "".join(f"{prim.name}.{prop.name}\n" for prim in prims for prop in prim.properties)


def render():
    _layer, prims = schema_prims()
    lines = [(DOCS / "spec-v1-intro.md").read_text(encoding="utf-8").rstrip()]
    lines.extend(["", "## Typed USD schema", "",
                  "Generated from `schema.usda`. Required fields are conditional on the solve profile.",
                  "A dash in the unit column indicates a nonphysical property or a unit",
                  "determined by the accompanying quantity or unit field. Typed APIs are",
                  "available to USD consumers. The solve reader uses the record profile",
                  "above and reads the typed OpenBoundaryAPI block.", ""])
    for prim in prims:
        lines.extend([f"### {prim.name}", "",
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
            presence, reader = "Optional", "—"
            if prim.name == "OpenBoundaryAPI":
                reader = "All record routes"
                presence = {
                    "method": "Required with block",
                    "center": "Required with block",
                    "innerRadius": "Required with block",
                    "outerRadius": "Required for shell transform",
                }.get(name, "Optional")
            elif prop.name == "model:name":
                presence, reader = "Required on record", "All record routes"
            if prop.name == "geometry:sourceFormat":
                meaning = "Interchange format of the source asset: text transmit (.x_t) or STEP"
            cells = [f"`{prop.name}`", kind, prop.customData.get("unit", "—"), presence, reader,
                     ", ".join(f"`{token}`" for token in tokens) or "—", meaning]
            lines.append("| " + " | ".join(str(cell).replace("|", r"\|").replace("\n", " ")
                                           for cell in cells) + " |")
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    (DOCS / "spec-v1.md").write_text(render(), encoding="utf-8", newline="\n")
