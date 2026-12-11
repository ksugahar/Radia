#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""policy_lint -- enforce the Sugahara-lab PUBLISH BOUNDARY on radia-mcp.

Two complementary guards live here:

A. STRUCTURE guard (``check_packaging``): MCP servers that TARGET / WRAP a
   commercial tool (vendor project-file converters, vendor wrappers) must NOT
   be published -- regardless of who wrote the code. "It's my own code" is not an exemption. Catches a wrapper
   wired into ``[project.scripts]`` or shipped in the wheel. It also keeps
   Optuna study/trial operation external to radia-mcp: use the official public
   ``optuna/optuna-mcp`` server, while radia-mcp keeps CAE objectives, design
   spaces, analysis helpers, and explicitly named MATLAB/Simulink differences.

B. PROVENANCE guard (``scan_text_tree``): public artifacts must NOT attribute
   verification to commercial / licensed tools, and must not leak internal
   filesystem paths. Per the lab boundary policy (2026-06-06): cite the open /
   published basis, but never write "vs FEMM <number>", "REAL commercial
   solver", a tool-attributed benchmark table, any lab-local
   ``S:`` / ``W:`` absolute path, a user-profile ``C:\\Users\\Administrator``
   path, an ``_crossval`` path, etc. A commercial-derived verification
   *number* may REMAIN, but reworded as a neutral "stored regression reference"
   WITHOUT the tool name. This scanner reports ``file:line: <reason>`` so each
   such leak can be scrubbed (number kept, attribution removed).

   ALLOWED (never flagged): open-source tool citations (NGSolve, ONELAB/GetDP,
   Gmsh), published method / author citations (e.g. "Abdel-Razek air-gap
   element", "Dowell", "Hollaus MSFEM"), generic "FEM" / "finite element", and
   formulation names ("A-Omega", "T-Omega"). Only tool-ATTRIBUTED verification
   and internal paths are flagged -- bare capability mentions are fine.  Open
   tools may be cited, but their lab-local clone / NAS paths must be replaced
   by repo-relative or generic corpus descriptions before publication.

   This file names no commercial product. The rules key on the generic words
   "commercial" / "vendor" / "licensed" and on FEMM (free; FEMM-parity is the
   project's stated open goal). Detection of vendor product NAMES is a
   separate, private rules file that is not part of this public package.

This is the executable form of "失敗からも lint に学ぶ": it turns the near-miss of
attributing public results to a commercial benchmark into a permanent,
CI-enforceable guard. Run it before any public commit / push / publish.

Usage:
  python tools/policy_lint.py [--root <radia-mcp dir>] [--strict] [--selftest]
      (default: run BOTH guards on the real package; exit 1 on any finding.)
  python tools/policy_lint.py --root <repo-root> --tracked-only
      (provenance-scan tracked src/examples/tests files from a public repo root;
       untracked private scratch files are ignored.)
  python tools/policy_lint.py --selftest
      (self-test the provenance patterns on crafted strings; no repo needed.)
"""
from __future__ import annotations

import argparse
import ast
import re
import subprocess
import sys
from pathlib import Path

try:
    import tomllib                       # Python 3.11+ (stdlib)
except ModuleNotFoundError:              # Python 3.10: tomllib is not in stdlib
    try:
        import tomli as tomllib          # drop-in backport (CI installs it on 3.10)
    except ModuleNotFoundError:          # provenance scan does not need toml
        tomllib = None

# ===========================================================================
# A. STRUCTURE guard -- packaging / wheel boundary (commercial wrappers)
# ===========================================================================
# Subpackages that WRAP a commercial tool -> must never be published.  Vendor
# project-file converters live in independent private repositories (root
# policy), so any public subpackage named as a converter or as vendor /
# commercial code is denied by NAME SHAPE -- no product list is needed.
HARD_DENY_RE = re.compile(r"(?:^|_)(?:vendor|commercial)(?:_|$)|_converter$",
                          re.IGNORECASE)
# Subpackages that CONTAIN commercial-tool content and need a human call on
# whether they belong in the public package (warn, don't hard-fail).
REVIEW = {
    "interop",            # radia <-> vendor / MATLAB interop tips
}
# Public modules whose FILENAME marks them as dedicated to a commercial tool
# warrant a human review for content / bench-number leakage. Filename-based
# on purpose: a free-text token scan would flag legitimate generic mentions
# ("a vendor project file") -- those are allowed; only content / models /
# bench numbers are not.
COMMERCIAL_NAME_RE = re.compile(r"(?:^|_)(?:vendor|commercial)(?:_|$)", re.IGNORECASE)
OPTUNA_EXTERNAL_DEPS = {"optuna", "optuna-mcp", "optuna-dashboard"}


def _requirement_name(req: str) -> str:
    """Return normalized distribution name from a PEP 508-ish requirement."""
    return re.split(r"[\[<>=!~;\s]", req, 1)[0].strip().lower().replace("_", "-")


def _subpackage_of(target: str) -> str | None:
    """'radia_mcp.vendor_converter.server:main' -> 'vendor_converter'."""
    mod = target.split(":", 1)[0]
    parts = mod.split(".")
    if len(parts) >= 2 and parts[0] == "radia_mcp":
        return parts[1]
    return None


def _optuna_imports(src: Path) -> list[str]:
    """Find direct imports of Optuna runtime packages inside public source."""
    findings = []
    if not src.exists():
        return findings
    for path in src.rglob("*.py"):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path))
        except SyntaxError as exc:
            findings.append(f"{path}: cannot parse Python source for policy lint: {exc}")
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root = alias.name.split(".", 1)[0].replace("_", "-").lower()
                    if root in OPTUNA_EXTERNAL_DEPS:
                        findings.append(
                            f"{path}:{node.lineno}: imports '{alias.name}'. "
                            "Optuna runtime/MCP operation must stay external to radia-mcp.")
            elif isinstance(node, ast.ImportFrom) and node.module:
                root = node.module.split(".", 1)[0].replace("_", "-").lower()
                if root in OPTUNA_EXTERNAL_DEPS:
                    findings.append(
                        f"{path}:{node.lineno}: imports from '{node.module}'. "
                        "Optuna runtime/MCP operation must stay external to radia-mcp.")
    return findings


def check_packaging(root: Path) -> tuple[list[str], list[str]]:
    """Structure guard: returns (errors, warnings) for the packaging boundary."""
    pyproject = root / "pyproject.toml"
    src = root / "src" / "radia_mcp"
    errors: list[str] = []
    warns: list[str] = []

    if tomllib is None or not pyproject.is_file():
        warns.append("[packaging] pyproject.toml unreadable (tomllib missing or "
                     "file absent) -- structure guard skipped.")
        return errors, warns

    with open(pyproject, "rb") as f:
        cfg = tomllib.load(f)

    scripts = cfg.get("project", {}).get("scripts", {})
    deps = cfg.get("project", {}).get("dependencies", [])
    optional_deps = cfg.get("project", {}).get("optional-dependencies", {})
    find = cfg.get("tool", {}).get("setuptools", {}).get("packages", {}).get("find", {})
    excludes = find.get("exclude", [])

    def _is_excluded(sub: str) -> bool:
        return any(sub in pat for pat in excludes)

    # 1) public console-script entry points must not point at a wrapper
    for name, target in scripts.items():
        sub = _subpackage_of(target)
        if sub and HARD_DENY_RE.search(sub):
            errors.append(
                f"[scripts] '{name} = {target}' publishes commercial-wrapper "
                f"subpackage '{sub}'. Remove from [project.scripts].")
        elif sub in REVIEW:
            warns.append(
                f"[scripts] '{name}' exposes REVIEW subpackage '{sub}' "
                f"(contains commercial content -- confirm it may be public).")
        if "optuna" in name.lower() or sub == "optuna":
            errors.append(
                f"[scripts] '{name} = {target}' publishes Optuna operation from "
                "radia-mcp. Use the official external optuna/optuna-mcp server "
                "instead; keep only CAE and MATLAB/Simulink difference support "
                "in radia-mcp.")

    # 1b) radia-mcp must not depend on Optuna runtime packages; users install
    #     optuna-mcp separately when they need Study/Trial/Dashboard operation.
    reqs: list[tuple[str, str]] = [("project.dependencies", r) for r in deps]
    for group, values in optional_deps.items():
        reqs.extend((f"project.optional-dependencies.{group}", r) for r in values)
    for group, req in reqs:
        if _requirement_name(req) in OPTUNA_EXTERNAL_DEPS:
            errors.append(
                f"[dependencies] {group} contains '{req}'. Optuna runtime/MCP "
                "packages are external to radia-mcp; install optuna-mcp "
                "separately.")

    # 1c) the old in-package radia_mcp.optuna server must not return.
    if (src / "optuna").is_dir():
        errors.append(
            "[source] radia_mcp.optuna exists in the public source tree. "
            "Optuna Study/Trial operation belongs to the external "
            "optuna/optuna-mcp package.")
    errors.extend(f"[source] {finding}" for finding in _optuna_imports(src))

    # 2) wrapper subpackages must be excluded from the wheel (packages.find)
    wrapper_subs = sorted(
        d.name for d in src.iterdir()
        if d.is_dir() and HARD_DENY_RE.search(d.name)
    ) if src.is_dir() else []
    for sub in wrapper_subs:
        if not _is_excluded(sub):
            errors.append(
                f"[packaging] subpackage '{sub}' is shipped in the wheel "
                f"(not in [tool.setuptools.packages.find] exclude). Add "
                f"'radia_mcp.{sub}*' to exclude, or relocate it out of src/.")
        # 3) even if excluded from the wheel, source in the public repo leaks on GitHub
        warns.append(
            f"[source] commercial-wrapper '{sub}' source still lives under "
            f"the public src/ tree -> relocate to a lab-private package for "
            f"full public-GitHub compliance.")

    # 4) dedicated commercial-tool modules in PUBLIC subpackages -> review for
    #    content / bench-number leakage (benchmark *mentions* are fine, so this
    #    is filename-based, not a free-text token scan).
    public_subs = set()
    for target in scripts.values():
        s = _subpackage_of(target)
        if s and not HARD_DENY_RE.search(s) and s not in REVIEW:
            public_subs.add(s)
    for sub in sorted(public_subs):
        d = src / sub
        if not d.is_dir():
            continue
        for py in sorted(d.rglob("*.py")):
            if COMMERCIAL_NAME_RE.search(py.stem):
                warns.append(
                    f"[content] {py.relative_to(root)} is a commercial-tool "
                    f"module in public subpackage '{sub}' -- review for content "
                    f"/ bench-number leakage (benchmark mentions are OK).")

    return errors, warns


# ===========================================================================
# B. PROVENANCE guard -- commercial-tool ATTRIBUTION + internal-path scan
# ===========================================================================
# Each rule is (compiled regex, human reason). A line that matches ANY rule is a
# finding. Rules are deliberately narrow: they fire on tool-ATTRIBUTED
# verification (a commercial tool adjacent to a number / another solver / a
# ground-truth claim) or on an internal filesystem path -- NOT on a bare
# capability mention, an open-source tool, or a published author/method.
# A commercial tool, written WITHOUT any product name: the generic words
# "commercial" / "vendor" / "licensed" followed (optionally after one
# qualifier such as "FE" or "RF") by a tool noun.  FEMM (free software) is
# kept by name because attributing a benchmark number to it is still a
# provenance leak, while "FEMM-parity" design references stay allowed.
_GENERIC_TOOL = (r"(?:commercial|vendor|licensed)(?:[\s-][\w/]+)?[\s-]"
                 r"(?:code|tool|solver|software|package|reference)s?")
_TOOL = r"(?:FEMM|" + _GENERIC_TOOL + r")"
# Tools whose INFLUENCE on a public capability must be hidden ("何から学んだかも隠す").
# FEMM is deliberately EXCLUDED: radia-ngsolve's "FEMM-parity" is the project's STATED open goal
# (allowlisted), so a FEMM design-reference is allowed; commercial design-references are not.
_REF_TOOL = r"(?:(?:commercial|vendor)(?:[\s-](?:tool|code|solver|CAD|modell?er|software))?)"
_ART = r"(?:(?:an?|the)\s+)?"
# A "value" token that signals a benchmark NUMBER (a MEASUREMENT), NOT a
# capability label ("prob1-4big") nor a VERSION ("FEMM 4.2", "release 6.2").
# A measurement is: signed; or %-suffixed; or a physical unit (T/H/us/...); or a
# decimal with >=2 fractional digits (0.2498, 269.62, 0.78) -- versions have a
# single fractional digit (4.2, 6.2) and are excluded. Must follow a value
# context char (space/=/() so a digit glued to letters ("prob1") does not count.
_NUM = (r"(?<=[\s=(])"
        r"(?:[-+]\d|"                              # signed value
        r"\d+(?:\.\d+)?\s*%|"                      # percent
        r"\d+(?:\.\d+)?\s*(?:[TH]|[µu][Hs])\b|"    # tesla / henry / us / uH
        r"\d+\.\d{2,}|"                            # decimal, >=2 frac (not 4.2)
        r"rad\s*=\s*\d)")

PROVENANCE_RULES: list[tuple[re.Pattern, str]] = [
    # --- tool-attributed VERIFICATION ------------------------------------
    (re.compile(r"\breal\s+(?:commercial|vendor|licensed|FEMM)\b", re.IGNORECASE),
     "commercial tool named as ground-truth ('REAL <tool>')"),
    (re.compile(r"\bvs\.?\s+" + _ART + _TOOL + r"\b", re.IGNORECASE),
     "verification attributed to a commercial tool ('vs <tool>')"),
    (re.compile(r"\b" + _TOOL + r"\b[^\n|]{0,24}?" + _NUM, re.IGNORECASE),
     "commercial tool adjacent to a benchmark number"),
    # markdown VALUE-ROW: a table row led by a commercial tool whose later
    # cell carries a number (e.g. '| commercial code (A-form) | <redacted> T |').
    (re.compile(r"^\s*\|\s*" + _TOOL + r"\b[^\n]*\|\s*[-+]?\d", re.IGNORECASE),
     "commercial tool leads a benchmark table value-row"),
    (re.compile(r"\b" + _TOOL + r"\b\s*(?:<?-+>|==|<->|<=>)\s*"
                r"(?:NGSolve|analytic|radia)", re.IGNORECASE),
     "tool-to-result agreement attributed to a commercial tool"),
    (re.compile(r"(?:NGSolve|analytic|radia)\s*(?:<?-+>|==|<->|<=>)\s*\b"
                + _TOOL + r"\b", re.IGNORECASE),
     "tool-to-result agreement attributed to a commercial tool"),
    (re.compile(r"\breference\s+commercial\s+(?:code|tool)\b", re.IGNORECASE),
     "result attributed to 'the reference commercial code'"),
    (re.compile(r"\b" + _TOOL + r"\b[^\n]{0,40}\bground[\s-]*truth\b", re.IGNORECASE),
     "commercial tool named as ground truth"),
    (re.compile(r"\bground[\s-]*truth\b[^\n]{0,40}\b" + _TOOL + r"\b", re.IGNORECASE),
     "commercial tool named as ground truth"),
    # --- commercial tool named as the DESIGN / CAPABILITY reference -------
    # "公開物では何から学んだかも隠す": a public capability described as
    # "<commercial>-modeller", "<vendor>-style", "<commercial tool>-equivalent",
    # "like a commercial tool", "what the vendor tool calls X", or "the
    # commercial tool's X verb" leaks a commercial tool as the SOURCE even with
    # no number. (FEMM-parity is the project's stated open goal, so _REF_TOOL
    # excludes FEMM.)
    (re.compile(r"\b(?:commercial|vendor)[\s-]modell?(?:er|ing|ed)\b", re.IGNORECASE),
     "commercial tool's modeller named as a reference ('<tool>-modeller / -modelling')"),
    (re.compile(r"\b" + _REF_TOOL + r"[\s-](?:equivalent|style|like)\b", re.IGNORECASE),
     "public capability described as commercial-tool-equivalent ('<tool>-equivalent / -style')"),
    (re.compile(r"\b(?:like|as in|mimic\w*|emulat\w*|modell?ed after|equivalent to|inspired by|"
                r"akin to)\s+" + _ART + _REF_TOOL + r"\b", re.IGNORECASE),
     "public capability attributed to a commercial tool as its model ('like <tool>')"),
    (re.compile(r"\bwhat\s+" + _ART + _REF_TOOL + r"\s+calls\b", re.IGNORECASE),
     "public capability described by what a commercial tool calls it"),
    (re.compile(r"\b" + _REF_TOOL + r"(?:'s)?\s+\w{2,14}\s+"
                r"(?:verb|feature|operation|primitive)\b", re.IGNORECASE),
     "commercial tool named as the source of a modelling verb / feature"),
    # --- internal / commercial-harness paths & identifiers ----------------
    # Public radia-mcp must not reveal lab-local drive topology.  Open-source
    # tools and literature corpora may be cited by name, but not by S:/ or W:/
    # clone/NAS paths.  Windows installation examples under C:/Program Files
    # and temporary examples under C:/temp are intentionally not matched here.
    (re.compile(r"(?<![A-Za-z])(?:file:///)?[SW]:[\\/]", re.IGNORECASE),
     "lab-local absolute drive path (S:/ or W:/)"),
    (re.compile(r"\\\\(?:\d{1,3}\.){3}\d{1,3}[\\/]", re.IGNORECASE),
     "lab-local UNC path with private network address"),
    (re.compile(r"\b(?:192\.168\.\d{1,3}\.\d{1,3}|192\.0\.2\.\d{1,3})\b"),
     "private LAN address leaked into public text"),
    (re.compile(r"\b00_CAE\b", re.IGNORECASE),
     "lab-local CAE workspace name leaked into public text"),
    (re.compile(r"\b[SW]:\s*(?:drive|scripts?|share)\b", re.IGNORECASE),
     "bare lab drive topology leaked into public text"),
    (re.compile(r"C:[\\/]Users[\\/][^\s\\/]+\b", re.IGNORECASE),
     "user-local absolute profile path"),
    (re.compile(r"<lab-local path>|private local path", re.IGNORECASE),
     "temporary scrub placeholder leaked into public text"),
    (re.compile(r"private\s+correspondence", re.IGNORECASE),
     "private correspondence/provenance note"),
    (re.compile(r"\b_crossval\b", re.IGNORECASE),
     "internal cross-validation path token (_crossval)"),
    (re.compile(r"[Cc]:[\\/]te?mp[\\/](?:cc_lab|cc_)", re.IGNORECASE),
     "commercial-tool verification harness path"),
    (re.compile(r"\bcc_lab\b"),
     "commercial-tool verification harness identifier (cc_lab)"),
    # --- provenance phrasing and private corpora ----------------------------
    (re.compile(r"\b(?:commercial|vendor|licensed)(?:[\s-](?:tool|code|solver))?"
                r"[\s-](?:derived|recorded|class)\b", re.IGNORECASE),
     "public content attributed to a commercial tool ('<tool>-derived / -recorded / -class')"),
    (re.compile(r"commercial-tool\s+corpus", re.IGNORECASE),
     "private commercial-tool corpus named as a source"),
    # --- personal data ------------------------------------------------------
    (re.compile(r"[A-Za-z0-9._%+-]+@(?!example\.(?:com|org)\b)(?!users\.noreply\.github\.com\b)"
                r"(?!anthropic\.com\b)[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*"
                r"\.(?:com|org|net|edu|gov|io|info|jp|uk|de|fr|cn|kr|ch|it|nl|se|au|ca|us|eu)\b"),
     "e-mail address in public text"),
    (re.compile(r"mail\.google\.com/mail", re.IGNORECASE),
     "exported private mail message in public text"),
]

# Lines containing any of these substrings are EXEMPT (allowlist): deliberate
# policy rows that legitimately carry contact data.
_ALLOW_SUBSTR = (
    "| **Contact** |",                      # deliberate maintainer contact row
)

# File globs to scan under each tree.
_SCAN_GLOBS = ("*.py", "*.md", "*.m", "*.wls", "*.json", "*.tex", "*.txt")
_SCAN_SUFFIXES = tuple(
    glob[1:] for glob in _SCAN_GLOBS if glob.startswith("*.") and len(glob) > 1
)
# Subtrees of the package to scan.
_SCAN_DIRS = ("src", "examples", "tests", "docs", "skills")
# The package's own prose, which ships with the distribution.
_SCAN_ROOT_FILES = ("CHANGELOG.md", "README.md", "CONTRIBUTING.md")
# Files exempt from the provenance scan: this guard's OWN test, which holds
# synthetic boundary-pattern fixtures (lab drive paths, wrapper names) on
# purpose -- they are not real attributions or leaks.
_EXEMPT_FILES = ("test_policy_lint.py",)


def _line_is_allowed(line: str) -> bool:
    return any(tok in line for tok in _ALLOW_SUBSTR)


def scan_text(text: str, label: str = "<string>") -> list[tuple[str, int, str]]:
    """Scan text; return list of (label, lineno, reason) provenance findings."""
    out: list[tuple[str, int, str]] = []
    for i, line in enumerate(text.splitlines(), 1):
        if _line_is_allowed(line):
            continue
        for rx, reason in PROVENANCE_RULES:
            if rx.search(line):
                out.append((label, i, reason))
                break          # one finding per line is enough to flag it
    return out


def scan_file(path: Path, root: Path | None = None) -> list[tuple[str, int, str]]:
    if path.name in _EXEMPT_FILES:
        return []
    try:
        text = path.read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError):
        return []
    label = path.relative_to(root).as_posix() if root else path.as_posix()
    return scan_text(text, label)


def _git_tracked_files(root: Path) -> list[Path] | None:
    """Return tracked files under the current git worktree, or None outside git."""
    try:
        top = subprocess.check_output(
            ["git", "-C", str(root), "rev-parse", "--show-toplevel"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        out = subprocess.check_output(
            ["git", "-C", top, "ls-files"],
            text=True,
            stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError):
        return None

    top_path = Path(top)
    tracked: list[Path] = []
    try:
        root_resolved = root.resolve()
    except OSError:
        root_resolved = root
    for rel in out.splitlines():
        candidate = (top_path / rel).resolve()
        try:
            candidate.relative_to(root_resolved)
        except ValueError:
            continue
        tracked.append(candidate)
    return tracked


def scan_text_tree(root: Path, *, tracked_only: bool = False) -> list[tuple[str, int, str]]:
    """Scan the scanned subtrees, and the package's own top-level prose.

    The root files are included because a CHANGELOG ships with the
    distribution and is the natural place to write down where a
    feature came from -- which is the leak these rules exist to
    stop, and was not being looked at.
    """
    findings: list[tuple[str, int, str]] = []
    seen: set[Path] = set()
    try:
        scan_root = root.resolve()
    except OSError:
        scan_root = root
    tracked = _git_tracked_files(root) if tracked_only else None

    if tracked_only and tracked is not None:
        scan_bases = [
            (scan_root / sub).resolve()
            for sub in _SCAN_DIRS
            if (scan_root / sub).is_dir()
        ]
        for f in sorted(tracked):
            if "__pycache__" in f.parts or f.suffix not in _SCAN_SUFFIXES:
                continue
            root_prose = f.parent == scan_root and f.name in _SCAN_ROOT_FILES
            if not root_prose and not any(_is_relative_to(f, base) for base in scan_bases):
                continue
            if f in seen:
                continue
            seen.add(f)
            findings.extend(scan_file(f, scan_root))
        return findings

    for sub in _SCAN_DIRS:
        base = root / sub
        if not base.is_dir():
            continue
        for glob in _SCAN_GLOBS:
            for f in sorted(base.rglob(glob)):
                if f in seen or "__pycache__" in f.parts:
                    continue
                seen.add(f)
                findings.extend(scan_file(f, root))
    for name in _SCAN_ROOT_FILES:
        f = root / name
        if f.is_file() and f not in seen:
            seen.add(f)
            findings.extend(scan_file(f, root))
    return findings


def _is_relative_to(path: Path, base: Path) -> bool:
    try:
        path.relative_to(base)
    except ValueError:
        return False
    return True


# ===========================================================================
# Self-test (no repo required): assert the provenance scanner's precision.
# ===========================================================================
def selftest() -> int:
    must_flag = [
        "vs FEMM rad=100.mat 0.78% of peak",
        "**+ real commercial solver 3-way (b2 <redacted> %)**",
        "ALL of #5-#12 directly confirmed against REAL commercial code",
        "| commercial code (A-form)          | <redacted> T | <redacted> %          |",
        "NGSolve F_z = <redacted> N vs commercial code <redacted> N (~<redacted> %)",
        "=> commercial solver <-> NGSolve agree to <redacted> %.",
        "every one a three-way agreement commercial code == analytic == NGSolve",
        "the lab's solver corpus (S:\\example-tool).",
        r"FEMM_DIR = r'W:\00_CAE\FEMM\example-case'",
        "Recipes/harnesses in `S:\\example-tool\\_crossval\\`",
        "harness lives in C:\\temp\\cc_lab (lab machine)",
        "a convergence study vs a commercial RF solver plus mesh-dependence",
        "the proposed method matches the commercial solver to <redacted> %",
        "validated against REAL licensed software",
        r"private validation mesh at S:\example-tool\_crossval\case.dat",
        r"licensed reference path W:\00_CAE\example-tool\_crossval\run.json",
        r"SYNTHETIC_PATH = r'W:\00_CAE\example-tool\example-record'",
        "Distilled from S:/ONELAB/ElectricMachines/",
        "distilled from s:/local/private/notes",
        r"absorbed from W:\synthetic-literature\example-topic corpus",
        r"see S:\example-tool\knowledge\example.py",
        r"C:\Users\example-user\.tool\skills\example-skill",
        r"pip install -e \\192.0.2.10\synthetic-share\example-repo",
        "ssh 192.0.2.10",
        "self-hosted CI runner cannot access S: drive",
        "the scrub left <lab-local path> in public docs",
        "Dave Meeker, private correspondence",
        # design / capability reference (no number) -- the leak class this guard catches:
        'The commercial-modeller "rotate with copies" verb',     # <tool>-modeller
        "a vendor-style near-field equivalent source",           # <tool>-style
        "NGSolve recipes for a commercial-tool-equivalent workflow",  # <tool>-equivalent
        "the sweep is modelled after the commercial CAD loft",   # 'modelled after <tool>'
        "this reproduces what the vendor modeller calls a Blend",  # 'what <tool> calls'
        "the commercial tool's sweep feature is reproduced here",  # "<tool>'s X feature"
        r"FEMM itself as the ground truth",
        "**radia** (0.2512 vs FEMM 0.2498)",
        "validated against ... the reference commercial code",
        r"distilled from S:\FEMM\example-notes\, S:\FEMM\example-case",
        r"S:/example-tool/example-case/example-paper",
        "Public-safe vendor-derived identity gates",             # provenance phrasing
        "the commercial-solver-recorded values",
        "the lab's internal commercial-tool corpus",
        "licensed solver <redacted> T reference",
        "contact: someone.private@kindai.ac.jp",                  # personal e-mail
        "https://mail.google.com/mail/u/1/?ik=e6531991ea",
    ]
    must_not_flag = [
        "# FEMM-parity on NGSolve -- executable, tested",         # bare framing
        "# Magnetics API (FEMM prob1-4big analogs)",              # capability label
        "Cross-check with the virtual work method (Coulomb 1983)",
        "the de-facto standard since Davat-Ren-Lajoie-Mangin (1985)",
        "This is the Arkkio formula (Arkkio 1987 PhD).",
        "an independent open-boundary axisymmetric reference, 0.78% of peak",
        "ONELAB GetDP is the canonical open-source reference",
        "validated to <2 % against a closed-form / exact reference",
        "Hollaus MSFEM multiscale formulation",
        "the A-Omega / T-Omega formulation names",
        "NGSolve reproduces the analytic 2/3 Br to 0.41 %",       # open tool + number
        "see CHANGELOG.md for per-release notes",
        "a temp file under C:\\temp\\foo.py is fine",             # generic C:\temp ok
        "| Capability | FEMM | commercial FE | radia-ngsolve | Strongest |",  # capability header
        "Distilled from the ONELAB/GetDP ElectricMachines templates",
        "absorbed from the lab literature corpus",
        "see the Cubit license knowledge module",
        # VERSION strings are not benchmark numbers:
        "in FEMM 4.2 (build dates 2018-2023).",
        "matches FEMM 4.2 production",
        "created with a commercial solver, release 6.2",
        "commercial high-frequency tools exist",                 # landscape, no attribution
        "other commercial-solver integration servers stay private",
        "candidate_doi='HTTPS://DOI.ORG/10.1109/tap.2006.880747'",
        "public-safe curated corpus",
        # FEMM design-references are ALLOWED (FEMM-parity is the stated open goal):
        "radia-ngsolve is FEMM-like -- the FEMM-parity goal",    # FEMM excluded from _REF_TOOL
        "the FEMM modeller workflow, reimplemented openly",      # FEMM, not a commercial tool
        # generic capability prose (no commercial tool named) stays clean:
        "a generic loft / sweep / shell modelling operation",
        "Co-Authored-By: Claude <noreply@anthropic.com>",
        "mailto:{contact} from RADIA_MCP_CONTACT_EMAIL",
        "pre = invM @ (kappa*Vrot.mat - surfcurl@invMH1@Vpot.mat@invMH1)",  # matmul, not e-mail
        "git -c user.email=test@example.invalid commit",
        "validation/force/validate_force_xval.py",                 # open validation script name
    ]
    fails = []
    for s in must_flag:
        if not scan_text(s):
            fails.append(f"MISSED (should flag): {s!r}")
    for s in must_not_flag:
        hits = scan_text(s)
        if hits:
            fails.append(f"FALSE POSITIVE (should NOT flag): {s!r} -> {hits[0][2]}")
    print("=" * 70)
    print("policy_lint provenance self-test")
    print("=" * 70)
    if fails:
        for f in fails:
            print("  [X]", f)
        print(f"\nSELFTEST FAIL ({len(fails)} case(s))")
        return 1
    print(f"  OK -- {len(must_flag)} flagged, {len(must_not_flag)} clean, all correct.")
    return 0


# ===========================================================================
# Entry point
# ===========================================================================
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="radia-mcp publish-boundary lint")
    ap.add_argument("--root", default=str(Path(__file__).resolve().parents[1]),
                    help="radia-mcp package dir (contains pyproject.toml)")
    ap.add_argument("--strict", action="store_true",
                    help="promote structure warnings to errors")
    ap.add_argument("--tracked-only", action="store_true",
                    help="provenance-scan only files tracked by git under root")
    ap.add_argument("--selftest", action="store_true",
                    help="run the provenance pattern self-test and exit")
    args = ap.parse_args(argv if argv is not None else None)

    if args.selftest:
        return selftest()

    root = Path(args.root)

    # --- A. structure guard ---
    errors, warns = check_packaging(root)

    # --- B. provenance guard ---
    findings = scan_text_tree(root, tracked_only=args.tracked_only)

    print("=" * 70)
    print("radia-mcp publish-boundary lint (CLAUDE.md 公開境界)")
    print("=" * 70)

    # report provenance findings (file:line: reason)
    suffix = " (git-tracked only)" if args.tracked_only else ""
    print(f"\nPROVENANCE (commercial-tool attribution / internal paths / personal data) in "
          f"src+examples+tests+docs+skills+root prose{suffix}:")
    if findings:
        for label, lineno, reason in findings:
            print(f"  {label}:{lineno}: {reason}")
        print(f"  -> {len(findings)} finding(s).")
    else:
        print("  OK -- no commercial-tool attribution or internal-path leaks.")

    # report structure findings
    if errors:
        print(f"\nSTRUCTURE ERRORS ({len(errors)}) -- block public publish:")
        for e in errors:
            print(f"  [X] {e}")
    if warns:
        print(f"\nSTRUCTURE WARNINGS ({len(warns)}):")
        for w in warns:
            print(f"  [!] {w}")
    if not errors and not warns:
        print("\nSTRUCTURE: OK -- no packaging-boundary issues.")

    fail = bool(errors) or bool(findings) or (args.strict and bool(warns))
    print("\nRESULT:", "FAIL" if fail else "PASS")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
