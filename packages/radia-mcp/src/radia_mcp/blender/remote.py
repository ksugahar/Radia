"""Run rendering worker modes on another Windows machine over SSH.

Render hosts are declared outside the repository in a JSON file named by
``RADIA_BLENDER_REMOTE_HOSTS``::

    {"gpu1": {"ssh": "gpu1", "exe": "C:/Program Files/Blender Foundation/Blender 5.2/blender.exe",
              "device": "OPTIX", "root": "C:/radia-blender-remote"}}

``ssh`` defaults to the host name and ``root`` to ``C:/radia-blender-remote``.
The remote machine runs Windows with OpenSSH, PowerShell 7 as the SSH shell
(it must print nothing on stdout at login) and key login.  Shared drives are
not needed: inputs go up with scp, Blender runs detached from the SSH session
on the remote disk (a dropped link does not stop it), the caller polls with
retries and fetches the outputs with scp.  Only the rendering modes run
remotely; reopening and checking stay on the local Blender, so a remote frame
is still verified by a second machine.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import time
import uuid
from pathlib import Path, PurePosixPath, PureWindowsPath

HOSTS_ENV = "RADIA_BLENDER_REMOTE_HOSTS"
RENDER_MODES = ("write", "write_lines", "render_video")
DEVICES = ("CPU", "CUDA", "OPTIX")
DEFAULT_ROOT = "C:/radia-blender-remote"
_ABS = re.compile(r"^(?:[A-Za-z]:[\\/]|\\\\)")
_RETRY_S = 20


def _error(msg):
    from .field_animation import BlenderWorkerError
    return BlenderWorkerError(msg)


def load_hosts():
    """Remote render hosts from the JSON file named by RADIA_BLENDER_REMOTE_HOSTS ({} when unset)."""
    path = os.environ.get(HOSTS_ENV, "").strip()
    if not path:
        return {}
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise _error(f"{HOSTS_ENV} file {path!r} cannot be read as JSON: {exc}") from None
    if not isinstance(data, dict):
        raise _error(f"{HOSTS_ENV} file must hold an object of host name -> settings")
    hosts = {}
    for name, cfg in data.items():
        if name == "local" or not isinstance(cfg, dict) or set(cfg) - {"ssh", "exe", "device", "root"}:
            raise _error(f"remote host {name!r}: settings are ssh, exe, device, root (and the name is not 'local')")
        h = {"ssh": cfg.get("ssh", name), "exe": cfg.get("exe"), "device": cfg.get("device", "CPU"),
             "root": cfg.get("root", DEFAULT_ROOT).replace("\\", "/").rstrip("/")}
        if not h["exe"] or h["device"] not in DEVICES or " " in h["root"] or not _ABS.match(h["root"]):
            raise _error(f"remote host {name!r}: exe is required, device one of {DEVICES}, "
                         "root an absolute path without spaces")
        hosts[name] = h
    return hosts


def check_hosts(names):
    """Validate a spec "hosts" list: 'local' or names declared in RADIA_BLENDER_REMOTE_HOSTS."""
    if not (isinstance(names, list) and names and all(isinstance(n, str) for n in names)):
        raise ValueError('hosts must be a non-empty list of names, e.g. ["local"]')
    known = load_hosts()
    unknown = [n for n in names if n != "local" and n not in known]
    if unknown:
        raise ValueError(f"render hosts {unknown} are not declared in {HOSTS_ENV} "
                         f"(declared: {sorted(known) or 'none'})")
    return names


def _request_path(value):
    if _ABS.match(value):
        return PureWindowsPath(value)
    return PurePosixPath(value)


def plan(req, job):
    """Rewrite absolute local paths in a request for the remote job folder.

    Existing files are inputs (uploaded to job/in).  Anything else is an output: a path with a
    suffix (a file, or a pattern such as name_{step:04d}.png) is written into its own folder
    job/out/NNNN that maps to the local parent folder; a path without one is a folder.
    Returns (remote request, {local input: remote}, {remote output folder: local folder}).
    """
    inputs, outputs = {}, {}

    def walk(v):
        if isinstance(v, str) and (p := _request_path(v)).is_absolute():
            local = Path(v)
            if local.is_file():
                key = str(local.resolve())
                if key not in inputs:
                    inputs[key] = f"{job}/in/{len(inputs):04d}_{p.name}"
                return inputs[key]
            r = f"{job}/out/{len(outputs):04d}"
            is_file = bool(p.suffix) and not local.is_dir()
            outputs[r] = str(p.parent if is_file else p)
            return f"{r}/{p.name}" if is_file else r
        if isinstance(v, list):
            return [walk(x) for x in v]
        if isinstance(v, dict):
            return {k: walk(x) for k, x in v.items()}
        return v

    return walk(req), inputs, outputs


def unmap(value, outputs):
    """Map remote output paths inside a worker result back to the local paths."""
    def walk(v):
        if isinstance(v, str):
            s = v.replace("\\", "/")
            for r, local in outputs.items():
                if s == r:
                    return local
                if s.startswith(r + "/"):
                    return str(_request_path(local) / s[len(r) + 1:])
            return v
        if isinstance(v, list):
            return [walk(x) for x in v]
        if isinstance(v, dict):
            return {k: walk(x) for k, x in v.items()}
        return v

    return walk(value)


def _call(argv, deadline, what):
    """Run ssh/scp, retrying through dropped links until the deadline."""
    last = None
    while True:
        p = subprocess.run(argv, capture_output=True, text=True, encoding="utf-8", errors="replace",
                           stdin=subprocess.DEVNULL)
        if p.returncode == 0:
            return p
        last = (p.stdout + p.stderr).strip()[-400:]
        if time.time() + _RETRY_S > deadline:
            raise _error(f"remote {what} failed until the deadline: {last}")
        time.sleep(_RETRY_S)


def _ssh(h, cmd):
    return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", "-o", "ServerAliveInterval=15", h["ssh"], cmd]


def _scp(*args):
    return ["scp", "-q", "-r", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20", *args]


def run_mode(name, worker, mode, req, workdir, timeout):
    """Run one rendering mode on remote host `name`; same contract as a local run_blender call."""
    h = load_hosts()[name]
    deadline = time.time() + timeout
    jid = f"job_{uuid.uuid4().hex[:12]}"
    job = f"{h['root']}/{jid}"
    rreq, inputs, outputs = plan(dict(req, spec=dict(req["spec"], device=h["device"])) if "spec" in req else req,
                                 job)
    stage = Path(workdir) / jid
    (stage / "in").mkdir(parents=True)
    for local, remote in inputs.items():
        shutil.copy2(local, stage / "in" / remote.rsplit("/", 1)[1])
    shutil.copy2(worker, stage / "worker.py")
    (stage / "request.json").write_text(json.dumps(rreq), encoding="utf-8")
    dirs = ", ".join(f"'{d}'" for d in [f"{job}/cwd", *outputs])
    (stage / "run.ps1").write_text(
        f"New-Item -ItemType Directory -Force {dirs} | Out-Null\n"
        f"Set-Location '{job}/cwd'\n"
        f"$a = @('--background', '--factory-startup', '--python-exit-code', '1', '--python', '{job}/worker.py', "
        f"'--', '{mode}', '{job}/request.json')\n"
        f"$p = Start-Process -FilePath '{h['exe']}' -ArgumentList $a -NoNewWindow -Wait -PassThru "
        f"-RedirectStandardOutput '{job}/blender.out' -RedirectStandardError '{job}/blender.err'\n"
        f"@{{rc = $p.ExitCode}} | ConvertTo-Json | Set-Content '{job}/done.json'\n", encoding="utf-8")
    _call(_ssh(h, f"New-Item -ItemType Directory -Force '{h['root']}' | Out-Null"), deadline, "mkdir")
    _call(_scp(str(stage), f"{h['ssh']}:{h['root']}/"), deadline, "upload")
    launch = ("(Invoke-CimMethod Win32_Process -MethodName Create -Arguments @{CommandLine = "
              f"'pwsh -NoProfile -ExecutionPolicy Bypass -File {job}/run.ps1'}}).ReturnValue")
    p = _call(_ssh(h, launch), deadline, "launch")
    if p.stdout.strip().splitlines()[-1:] != ["0"]:
        raise _error(f"remote launch on {name} returned {p.stdout.strip()[-200:]}")
    while _call(_ssh(h, f"Test-Path '{job}/done.json'"), deadline, "poll").stdout.strip() != "True":
        if time.time() > deadline:
            raise subprocess.TimeoutExpired(f"remote {mode} on {name}", timeout)
        time.sleep(10)
    back = stage / "back"
    back.mkdir()
    _call(_scp(f"{h['ssh']}:{job}/done.json", f"{h['ssh']}:{job}/blender.out", f"{h['ssh']}:{job}/blender.err",
               str(back)), deadline, "fetch logs")
    rc = json.loads((back / "done.json").read_text(encoding="utf-8-sig"))["rc"]
    if outputs:
        _call(_scp(f"{h['ssh']}:{job}/out", str(back)), deadline, "fetch outputs")
    for r, local in outputs.items():
        src = back / "out" / r.rsplit("/", 1)[1]
        if src.is_dir():
            shutil.copytree(src, local, dirs_exist_ok=True)
    res = Path(req["result_path"])
    if res.is_file():
        res.write_text(json.dumps(unmap(json.loads(res.read_text(encoding="utf-8")), outputs)), encoding="utf-8")
    if rc == 0:
        _call(_ssh(h, f"Remove-Item -Recurse -Force '{job}'"), deadline, "cleanup")
    out = (back / "blender.out").read_text(encoding="utf-8", errors="replace")
    err = (back / "blender.err").read_text(encoding="utf-8", errors="replace")
    return subprocess.CompletedProcess([name, mode], rc, out, err)
