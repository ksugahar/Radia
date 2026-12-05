"""Write the handoff fixtures with the upstream build123d-mcp export tool.

Run with the interpreter that has upstream build123d-mcp installed, from this
folder:  <upstream python> generate.py
It writes base.step, assembly.step and provenance.json beside this file.
Nothing from radia_mcp is imported: the files must come from upstream code.
"""

import hashlib
import importlib.metadata as metadata
import json
import os
from pathlib import Path

from build123d_mcp.session import Session
from build123d_mcp.tools.execute import execute_code
from build123d_mcp.tools.export import export_file

HERE = Path(__file__).resolve().parent

MODEL = """
from build123d import Box, Cylinder, Pos
# Millimetres. Base 30 x 20 x 6 with a 1 mm hole (too small to print or mesh
# cheaply) and a 4 mm hole that holds a 3 mm pin with 0.5 mm radial clearance.
base = Pos(15, 10, 3) * Box(30, 20, 6)
base -= Pos(8, 10, 3) * Cylinder(0.5, 6)
base -= Pos(20, 10, 3) * Cylinder(2.0, 6)
pin = Pos(20, 10, 7) * Cylinder(1.5, 10)
show(base, "base")
show(pin, "pin")
"""


def main():
    os.chdir(HERE)
    session = Session()
    print(execute_code(session, MODEL))
    print(export_file(session, "base.step", "step", "base"))
    print(export_file(session, "assembly.step", "step", "*"))
    record = {
        "writer": "build123d-mcp export_file (upstream pzfreo/build123d-mcp)",
        "build123d_mcp": metadata.version("build123d-mcp"),
        "build123d": metadata.version("build123d"),
        "model": MODEL.strip(),
        "sha256": {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                   for name in ("base.step", "assembly.step")},
    }
    (HERE / "provenance.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
