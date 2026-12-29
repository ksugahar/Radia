---
name: linux-build
description: Build and verify Radia CPU extensions from source on Linux using tools/build_linux.py. Use for x86_64 Intel LLVM with oneMKL or aarch64 GCC with NVPL.
---

# Build Radia from source on Linux

Read the [Linux HPC build guide](../../../docs/compilation/linux-hpc.md) and
check [build_linux.py](../../../tools/build_linux.py) at the selected revision.
For a user installation, start from a release tag. For development, record the
exact source revision being tested.

## Prepare the target environment

- Product toolchains are Intel LLVM with oneMKL LP64 for Linux x86 CPU builds
  and MSVC on Windows. The Wisteria-A GPU toolchain is to be confirmed
  after access approval. For user-ordered large upstream changes, use GCC on Type I
  (`--profile t1-gcc-test` with GCC 14) for compatibility builds only. These
  builds are excluded from distribution.
- On hosts with multiple Python development SDKs, bind the matching headers
  and embedding library through job-local CMake toolchain settings
  (`Python3_INCLUDE_DIR`, `Python3_LIBRARY`) as well as the venv interpreter.
  Check all three resolved paths in CMakeCache.txt. An interpreter-only pin
  can let nested SDK discovery build against a newer Python minor release.
- Resolve compiler, library and module locations on the target host. Site
  module names, library paths and scheduler allocations depend on the site.
  Use a fresh job environment and a separate build directory. Set the job
  count within the allocated resources.
- Match NGSolve and Netgen to the selected checkout's pyproject.toml. On x86_64
  the guide assumes an already reviewed MKL dependency environment. The
  repository has no hash-locked recipe for preparing it. On aarch64, prepare
  NGSolve/Netgen with OCC, NumPy and SciPy against the same NVPL provider
  before building Radia. Stop if the required
  provider or ABI cannot be established. Follow the guide's architecture
  commands and inspect the relevant flags with python tools/build_linux.py --help.

## Version metadata when rebuilding the fork SDK

Verify the release tag's commit and tree and retain a bundle with the original
tag. Before building a wheel, check that Git's description comes from the
numeric version tag. Some NGSolve revisions call unfiltered
`git describe --tags` in the wheel metadata provider. A nonnumeric release label
can then produce an invalid PEP 440 version before compilation.
With the exact commit checked out in an isolated build copy, keep the numeric
tag history and remove the release label from that copy's refs so the metadata
provider uses the numeric version. Recheck the commit, tree and description
before the build. Leave the upstream tag and the retained bundle intact.

## x86_64 notes from a 5.5.0 build

These held for one x86_64 site with Intel LLVM and oneMKL. Recheck them on
yours.

- Install the exact fork SDK named in `pyproject.toml`
  (`ngsolve-radia`/`netgen-mesher-radia` from PyPI). A site rebuild of the same
  fork source with a local version label passes the runtime SDK check, but
  conflicts with the wheel's `Requires-Dist`, so `pip check` fails.
- For an offline compute node, run `pip download` on a networked node with
  every manylinux tag from `manylinux_2_17` to `manylinux_2_34`, because some
  dependencies (for example `netgen-occt`) ship only older tags. Include the
  runtime dependencies `intel-cmplr-lib-rt` and `mkl`. Hash every file, then
  install with `--no-index --require-hashes --no-deps` and run `pip check`.
- Give `icpx` a recent GNU libstdc++ through `--gcc-toolchain`. Build against
  the site oneMKL (`MKLROOT`) and keep `MKL_THREADING_LAYER=SEQUENTIAL`,
  `MKL_INTERFACE_LAYER=LP64` and one thread per process.
- `build_linux.py` puts the modules into `src/radia`. Then
  `python -m build --wheel --no-isolation` packages that prebuilt payload,
  because `setup.py` compiles nothing. The result is a `linux_x86_64` wheel,
  not a manylinux wheel: keep it site-internal.
- `tests/conftest.py` puts the checkout's `src` first, so tiers test the build
  tree. Check the installed wheel separately: fresh venv, `--no-deps` install,
  then import with `-I` from an empty directory and confirm `radia.__file__` is
  inside that venv. Rename the build venv first, because the modules keep its
  absolute RUNPATH until you rewrite it to `$ORIGIN`-relative paths.
- Run the tiers with `tools/run_test_tier.py`, using the same profiles and the
  same per-tier `PYTHONPATH` as `.github/workflows/build-test.yml`. Subprocess
  tests start a fresh interpreter, which needs `src` on `PYTHONPATH`. Do not add
  `packages/radia-simulink/src`: radia-simulink is a later, Windows-only step,
  and a radia test that needs it is a defect. Include `build123d>=0.15` (which brings `nanocct`) and `mcp` in the test closure. When the scheduler's debug queue is short,
  chain separate build and test jobs.

## Verify and report

When qualifying NGSolve itself from source with the upstream test suite,
record the available sparse inverses separately from the suite's chosen
default inverse. Every fork build disables UMFPACK and PARDISO. Keep
dependency-only and source-change runs separate when
attributing failures.

Run the build on the target, import the rebuilt extensions in a fresh Python
process, and run the relevant numerical checks from the guide. Record source
revision, architecture, dependency versions, compiler, provider and check
results. Report skipped checks explicitly. Keep linux-build.json and any
.so.build.json sidecars private because they can include site-specific paths
(for example, in ldd output). The sidecars require --require-clean-source.

The earlier trial described in the guide does not establish support for the
versions pinned in the selected checkout's pyproject.toml or for another site stack. Verify each target environment before describing it as supported.
This skill covers CPU source builds. GPU builds and Linux wheel publication
are outside this procedure.

## Hosted CPU wheel

Dispatch `.github/workflows/linux-cpu-wheel.yml` at the fixed main SHA. Its
container reuses the fork SDK's glibc baseline and Intel compiler series.
Build with the distribution's matching CPython 3.12 interpreter and development
RPMs for the CMake embedding prerequisite. Check the repaired wheel with
stock manylinux CPython in a fresh venv after hiding the build venv. Record
the image digest, compiler version, auditwheel output, suite results and
wheel digest.
