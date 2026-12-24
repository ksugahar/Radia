"""Shared USD file-opening diagnostics."""


def _open_stage(path, *, anonymous=False):
    from pxr import Sdf, Tf, Usd

    try:
        source = Sdf.Layer.OpenAsAnonymous(str(path)) if anonymous else str(path)
        stage = Usd.Stage.Open(source) if source is not None else None
    except Tf.ErrorException as exc:
        raise ValueError("Could not open USD file") from exc
    if not stage:
        raise ValueError("Could not open USD file")
    return stage


