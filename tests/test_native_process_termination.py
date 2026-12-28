from collections import Counter
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
CALL = re.compile(r"\b(?:exit|_exit|_Exit|quick_exit|abort|MPI_Abort|terminate|assert)\s*\(")
TOKEN = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\])*"|\'(?:\\.|[^\'\\])*\'', re.S)
NATIVE_SUFFIXES = {".c", ".cc", ".cpp", ".h", ".hpp", ".inc", ".cu", ".cuh"}

# Existing calls outside the HACApK build are tracked by file and call.
EXISTING = {
    "core/rad_blas.h": Counter({"abort": 2}),
    "ext/ams/include/ams/core/sparse_matrix_view.hpp": Counter({"assert": 6}),
    "ext/ams/include/ams/core/preconditioner.hpp": Counter({"assert": 1}),
}


def test_native_sources_do_not_add_process_termination():
    """Guards: solver error paths cannot introduce new process-ending calls."""
    source = ROOT / "src"
    found = {}
    for path in source.rglob("*"):
        if path.suffix in NATIVE_SUFFIXES and path.is_file():
            code = TOKEN.sub(" ", path.read_text(encoding="utf-8", errors="replace"))
            calls = Counter(match[0].split("(")[0].strip() for match in CALL.finditer(code))
            if calls:
                found[path.relative_to(source).as_posix()] = calls
    unexpected = {
        path: calls - EXISTING.get(path, Counter())
        for path, calls in found.items()
        if calls - EXISTING.get(path, Counter())
    }
    assert not unexpected
