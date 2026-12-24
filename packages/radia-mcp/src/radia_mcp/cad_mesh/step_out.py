"""A STEP file with one named part per body, for Onshape and other CAD.  Face names do not travel in STEP; inherit finds them again."""
from ._optional import optional

import copy
import os
import re
import uuid

from .model import ModelError, _rename, need, usable


def _coded(name):
    """STEP is an ASCII file: other letters are written as \\X2\\ and their UTF-16 code (ISO 10303-21)"""
    return re.sub(r"[^\x20-\x7e]+", lambda t: "\\X2\\" + t[0].encode("utf-16-be").hex().upper() + "\\X0\\", name)


def write_step(shape, bodies, path, label="model"):
    """shape: a read STEP; bodies {name: body}.  The file is read back, and takes its place only if every name is still there."""
    need(bodies, "no body has a name")
    parts, names = [], [*bodies, label]
    usable(label, "label")
    normalized = [n.replace("/", "_") for n in bodies if isinstance(n, str)]
    need(len(set(normalized)) == len(normalized), "STEP names collide after replacing '/' with '_'")
    b = optional("build123d")
    mark = [f"NAME{k}OF{len(names)}" for k in range(len(names))]  # written first: the writer wraps lines inside long names
    for n, i, q in zip(bodies, bodies.values(), mark):
        usable(n, "bodies")
        need(i in shape.volumes_m3, f"{n}: there is no body {i}")
        p = copy.deepcopy(shape.native[i])  # equal parts share one shape in STEP, and would share one name
        p.label = q
        parts.append(p)
    folder, file = os.path.split(os.path.abspath(path))
    need(os.path.isdir(folder), f"{path}: no such folder")
    draft = os.path.join(folder, f"{file}.new-{uuid.uuid4().hex[:12]}.step")
    try:
        need(b.export_step(b.Compound(label=mark[-1], children=parts), draft), f"{path} was not written")
        with open(draft, encoding="latin-1", newline="") as f:
            text = f.read()
        at = dict(zip(mark, names))
        text = re.sub(r"NAME\d+OF\d+", lambda t: _coded(at.get(t[0], t[0])), text)
        with open(draft, "w", encoding="latin-1", newline="") as f:
            f.write(text)
        back = b.import_step(draft)
        read = lambda n: n.replace("/", "_")  # so does build123d when it reads
        have = {read(q.label): q.volume for q in back.children}
        lost = [n for n, p in zip(bodies, parts)
                if read(n) not in have or abs(have.pop(read(n)) / p.volume - 1) >= 1e-6]
        need(not lost and not have and len(back.children) == len(parts) and read(back.label) == read(label),
             f"STEP did not take the names {lost or [label]}")
        _rename(draft, path)
    except OSError as e:
        raise ModelError(f"{path} cannot be written, perhaps it is open in another program ({e})") from e
    finally:
        if os.path.exists(draft):
            os.remove(draft)
    return path
