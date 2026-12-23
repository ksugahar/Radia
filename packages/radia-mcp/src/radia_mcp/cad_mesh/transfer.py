"""Carry explicitly mapped CAD names between two STEP shapes."""
from pathlib import Path

from .edited import ASK, inherit, inherit_bodies
from .model import load, need, save
from .shapes import read


def carry_step_names(folder, old_step, edited_step, output_folder, edited_unit="mm", overwrite=False):
    source = Path(folder).resolve()
    edited = Path(edited_step).resolve()
    output = Path(output_folder).resolve()
    need(output != source and output not in source.parents and output not in edited.parents,
         "the output folder must be separate from the input files")
    need(overwrite or not (output / "model.json").exists(), f"{output} already holds a model")
    model, _ = load(source)
    entry = next((shape for shape in model["shapes"] if shape["file"] == old_step), None)
    need(entry is not None, f"{old_step!r} is not a shape in the input folder")
    need(Path(old_step).suffix.lower() in (".step", ".stp") and edited.suffix.lower() in (".step", ".stp"),
         "both input shapes must be STEP files")
    old = read(source / old_step, entry["unit"])
    new = read(edited, edited_unit)
    names, questions, transferred = {}, {}, {}
    for group, key in (("regions", "bodies"), ("faces", "faces")):
        mapped, questions[group], transferred[group] = {}, {}, {}
        for name, row in model[group].items():
            find = row.get("find") or {}
            indices = find.get(key)
            supported = {"by", "shape", key}
            if group == "faces":
                supported.add("region")
            if find.keys() - supported:
                questions[group][name] = {"status": ASK, "why": "the selector has keys that cannot be carried", "candidates": []}
                continue
            if "region" in find and find["region"] not in names["regions"]:
                questions[group][name] = {"status": ASK, "why": "the selector region was not carried", "candidates": []}
                continue
            if find.get("by") != "shape" or find.get("shape") != old_step or not indices or (key == "bodies" and len(indices) != 1):
                questions[group][name] = {"status": ASK, "why": "the name has no supported mapping on the original STEP file", "candidates": []}
                continue
            mapped[name] = indices[0] if key == "bodies" else indices
        results = inherit_bodies(old, mapped, new) if key == "bodies" and mapped else {}
        if key == "faces" and mapped:
            results, _ = inherit(old, mapped, new)
        names[group] = {}
        for name, row in results.items():
            if row["status"] == ASK:
                questions[group][name] = dict(row)
                continue
            indices = [row["body"]] if key == "bodies" else row["faces"]
            names[group][name] = {"origin": model[group][name]["origin"],
                                 "find": {"by": "shape", "shape": edited.name, key: indices}}
            find = model[group][name]["find"]
            if "region" in find:
                names[group][name]["find"]["region"] = find["region"]
            transferred[group][name] = dict(row)
    save(output, names, shapes=[(edited, edited.name, edited_unit)], overwrite=overwrite)
    not_carried = {}
    for group in ("coils", "edges", "nodes", "interfaces"):
        if model.get(group):
            not_carried[group] = sorted(model[group])
    for field in ("mesh", "mesh_request", "periodic", "recipe"):
        if model.get(field):
            not_carried[field] = True
    other_shapes = sorted(shape["file"] for shape in model["shapes"] if shape["file"] != old_step)
    if other_shapes:
        not_carried["shapes"] = other_shapes
    return {"output_folder": str(output), "names": transferred, "questions": questions,
            "not_carried": not_carried}
