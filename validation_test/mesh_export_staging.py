"""Stage replacement meshes beside their destinations until validation succeeds."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory


def publish_files(pairs, stage: Path) -> None:
    """Replace validated artifacts, restoring prior files if replacement fails."""
    backups = {}
    published = []
    try:
        for index, (source, destination) in enumerate(pairs):
            if destination.exists():
                backup = stage / f"backup-{index}"
                os.replace(destination, backup)
                backups[destination] = backup
            os.replace(source, destination)
            published.append(destination)
    except OSError:
        for destination in reversed(published):
            if destination not in backups:
                destination.unlink()
        for destination, backup in reversed(backups.items()):
            os.replace(backup, destination)
        raise


def checked_export(run_export, journal, vol, order, *, validate=None, **kwargs):
    """Run the external exporter and gate the staged mesh before replacement."""
    from radia.vol_check import LoadCheckedMesh

    vol = Path(vol).resolve()
    vol.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".mesh-", dir=vol.parent) as directory:
        stage = Path(directory)
        candidate = stage / vol.name
        status = run_export(journal, candidate, order, **kwargs)
        if status.get("status") != "ok":
            raise RuntimeError(f"Mesh export failed for {journal}: "
                               f"{status.get('error_type')}: {status.get('error')}")
        _, report = LoadCheckedMesh(candidate, min_curve_order=order)
        if not report["passed"]:
            raise RuntimeError(f"check-vol rejected {vol}: " + "; ".join(report["warnings"]))
        if validate is not None:
            validate(candidate)
        suffixes = ("", ".json", ".cub5") if status.get("generated_cub5") else ("", ".json")
        pairs = [(Path(str(candidate) + suffix), Path(str(vol) + suffix)) for suffix in suffixes]
        publish_files(pairs, stage)
        if status.get("generated_cub5"):
            status["source_cub5"] = str(Path(str(vol) + ".cub5"))
        return status
