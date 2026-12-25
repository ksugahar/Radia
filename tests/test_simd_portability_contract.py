"""Guards: the core compiles for baseline x86-64, the target of the Linux wheel.

Assumes: MSVC accepts AVX intrinsics without an option, so a Windows build does not show the error.
"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def test_avx_intrinsics_have_a_baseline_alternative():
    unguarded = []
    for path in sorted((ROOT / "src/core").iterdir()):
        if path.suffix not in {".h", ".hpp", ".cpp", ".inc"}:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        if re.search(r"\b(_mm256_|_mm512_|__m256|__m512)", text) and "defined(__AVX" not in text:
            unguarded.append(path.name)
    assert not unguarded, f"AVX intrinsics without a defined(__AVX__) alternative: {unguarded}; use rad_quad_pack.h"
