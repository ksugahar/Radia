"""Guards: remote render hosts (radia_mcp.blender.remote) - host file checks, request path rewriting both ways,
and that only the rendering modes leave this machine.

Assumes: no SSH is needed; the remote call itself is replaced by a recorder.  A live remote run is checked by
hand on a configured host (the host file stays outside the repository).
"""
import json
import subprocess
from pathlib import Path, PurePosixPath, PureWindowsPath

import pytest

from radia_mcp.blender import field_animation as fa
from radia_mcp.blender import remote


def _hosts(tmp_path, monkeypatch, data):
    p = tmp_path / "hosts.json"
    p.write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setenv(remote.HOSTS_ENV, str(p))


def test_host_file_is_checked(tmp_path, monkeypatch):
    monkeypatch.delenv(remote.HOSTS_ENV, raising=False)
    assert remote.load_hosts() == {}
    assert remote.check_hosts(["local"]) == ["local"]
    with pytest.raises(ValueError, match="not declared"):
        remote.check_hosts(["gpu1"])
    with pytest.raises(ValueError, match="non-empty list"):
        remote.check_hosts([])
    _hosts(tmp_path, monkeypatch, {"gpu1": {"exe": "C:/b/blender.exe", "device": "OPTIX"}})
    h = remote.load_hosts()["gpu1"]
    assert h == {"ssh": "gpu1", "exe": "C:/b/blender.exe", "device": "OPTIX", "root": remote.DEFAULT_ROOT}, h
    assert remote.check_hosts(["gpu1", "local"]) == ["gpu1", "local"]
    for bad in ({"gpu1": {"device": "OPTIX"}}, {"gpu1": {"exe": "x", "device": "HIP"}},
                {"gpu1": {"exe": "x", "root": "C:/with space"}}, {"local": {"exe": "x"}},
                {"gpu1": {"exe": "x", "colour": 1}}):
        _hosts(tmp_path, monkeypatch, bad)
        with pytest.raises(fa.BlenderWorkerError):
            remote.load_hosts()


@pytest.mark.parametrize("root", [None, PurePosixPath("/tmp/request"), PureWindowsPath("C:/request")])
def test_paths_are_rewritten_and_mapped_back(tmp_path, monkeypatch, root):
    existing = tmp_path / "payload.json"
    existing.write_text("{}", encoding="utf-8")
    if root is None:
        root = tmp_path
    else:
        local_paths = {str(root / existing.name): existing}
        monkeypatch.setattr(remote, "Path", lambda value: local_paths.get(value, tmp_path / "missing"))
    payload = root / existing.name
    out = root / "out"
    req = {"payload_path": str(payload), "frames": [[0, str(payload)], [1, str(payload)]],
           "frames_dir": str(out / "frames"), "blend_path": str(out / "a.blend"),
           "preview_pattern": str(out / "a_{step:04d}.png"), "title": "B lines", "video_path": None}
    job = "C:/r/job_1"
    rreq, inputs, outputs = remote.plan(req, job)
    assert list(inputs.values()) == [f"{job}/in/0000_payload.json"], inputs   # one upload for a repeated input
    assert rreq["payload_path"] == rreq["frames"][1][1] == f"{job}/in/0000_payload.json"
    assert rreq["frames_dir"] == f"{job}/out/0000" and outputs[f"{job}/out/0000"] == str(out / "frames")
    assert rreq["blend_path"] == f"{job}/out/0001/a.blend" and outputs[f"{job}/out/0001"] == str(out)
    assert rreq["preview_pattern"] == f"{job}/out/0002/a_{{step:04d}}.png"
    assert rreq["title"] == "B lines" and rreq["video_path"] is None
    back = remote.unmap({"blend_path": "C:\\r\\job_1\\out\\0001\\a.blend",
                         "previews": [f"{job}/out/0002/a_0003.png"], "frames": [f"{job}/out/0000/0007.png"],
                         "note": "C:/elsewhere/x.png"}, outputs)
    assert back["blend_path"] == str(out / "a.blend"), back
    assert back["previews"] == [str(out / "a_0003.png")] and back["frames"] == [str(out / "frames" / "0007.png")]
    assert back["note"] == "C:/elsewhere/x.png"


def test_only_rendering_modes_go_remote(tmp_path, monkeypatch):
    _hosts(tmp_path, monkeypatch, {"gpu1": {"exe": "C:/b/blender.exe", "device": "OPTIX"}})
    calls = []

    def fake_remote(name, worker, mode, req, workdir, timeout):
        calls.append(("remote", name, mode))
        return _ok(req)

    def fake_local(exe, worker, args, *, cwd, timeout):
        calls.append(("local", args[0]))
        return _ok(json.loads(Path(args[1]).read_text(encoding="utf-8")))

    def _ok(req):
        Path(req["result_path"]).write_text("{}", encoding="utf-8")
        return subprocess.CompletedProcess([], 0, "", "")

    monkeypatch.setattr(remote, "run_mode", fake_remote)
    monkeypatch.setattr(fa, "run_blender", fake_local)
    for mode in ("write", "write_lines", "render_video", "inspect", "inspect_lines", "build_edit", "inspect_edit"):
        fa._run("exe", "worker.py", mode, {"spec": {}}, tmp_path, 10, host="gpu1")
    fa._run("exe", "worker.py", "render_video", {"spec": {}}, tmp_path, 10)
    assert calls == [("remote", "gpu1", "write"), ("remote", "gpu1", "write_lines"),
                     ("remote", "gpu1", "render_video"), ("local", "inspect"), ("local", "inspect_lines"),
                     ("local", "build_edit"), ("local", "inspect_edit"), ("local", "render_video")], calls
