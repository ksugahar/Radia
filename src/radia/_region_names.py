"""Translate literal mesh labels at NGSolve's regular-expression interfaces."""

import re


def exact_pattern(names):
    """Return a selector matching the supplied literal labels."""
    return "|".join(re.escape(name) for name in names)


def exact_keys(mapping):
    """Escape literal mesh labels used as coefficient-function keys."""
    return {re.escape(name): value for name, value in mapping.items()}


def material_values_by_label(mesh, values):
    """Resolve a mapping whose keys admit both labels and NGSolve patterns.

    A key present in the mesh is a literal label. Other keys are selectors.
    Later entries take precedence when multiple keys select the same label.
    """
    labels = tuple(mesh.GetMaterials())
    resolved = {}
    for key, value in values.items():
        if key in labels:
            resolved[key] = value
        else:
            # radia-lint: allow region-name-regex-mismatch: unmatched keys are patterns.
            mask = mesh.Materials(key).Mask()
            resolved.update((label, value) for label, match in zip(labels, mask) if match)
    return resolved


def _resolve_region_patterns(patterns, labels, select, argument):
    """Resolve each nonempty full-match pattern to concrete mesh labels."""
    labels = tuple(labels)
    patterns = (patterns,) if isinstance(patterns, str) else patterns
    matched = set()
    for pattern in patterns:
        names = {label for label, hit in zip(labels, select(pattern).Mask()) if hit} if pattern else set()
        if not names:
            raise ValueError(f"{argument} pattern {pattern!r} selects no regions; "
                             f"mesh labels: {sorted(set(labels))}")
        matched.update(names)
    return tuple(dict.fromkeys(label for label in labels if label in matched))


def _kelvin_material_labels(mesh, patterns):
    return _resolve_region_patterns(patterns, mesh.GetMaterials(), mesh.Materials, "kelvin_mats")


def _resolve_boundary_patterns(mesh, pattern, argument):
    pattern = str(pattern or "")
    if not pattern.strip():
        pattern = ""
    try:
        return _resolve_region_patterns(pattern, mesh.GetBoundaries(), mesh.Boundaries, argument)
    except RuntimeError as exc:
        raise ValueError(f"{argument}={pattern!r} is not a valid boundary expression: {exc}") from exc
