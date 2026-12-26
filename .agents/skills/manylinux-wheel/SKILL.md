---
name: manylinux-wheel
description: Build, repair and test a manylinux_2_28 x86_64 CPU wheel with Intel oneAPI on a GitHub-hosted runner. Use for the radia Linux CPU wheel lane and any other hosted manylinux lane; read before changing such a lane and fold every new failure back into this skill.
---

# Hosted manylinux CPU wheels (Intel oneAPI)

A hosted manylinux wheel is a different product from a site build on a
cluster: different compiler installation, container, glibc baseline and
linker search path. Do not port site build steps into the hosted lane, and do
not port hosted steps to a site. Use this procedure, which builds the published
NGSolve/Netgen fork manylinux wheels (fork repository:
`.github/workflows/fork-manylinux-cpu.yml` and `tools/build_manylinux_cpu.sh`).

## Lane shape

- Runner `ubuntu-24.04`. Pull `quay.io/pypa/manylinux_2_28_x86_64` by an
  exact `@sha256:` digest, verify the digest after the pull, record it, and
  run with `docker run --pull=never` on the image id.
- Never size `docker --cpus` or the job count above the runner's CPUs: take
  them from `nproc` inside the container.
- Redirect the whole step with `exec > >(tee evidence/build-step.log) 2>&1`
  and upload `evidence/` with `if: always()`, so a failure is diagnosable
  from GitHub. The script runs under `set -Eeuo pipefail` with an ERR trap
  that prints the failing command and line.
- Keep the YAML to one call of a checked-in script per step.

## Intel oneAPI inside the container

- Add Intel's yum repository with `gpgcheck=1` and `repo_gpgcheck=1`, then
  `dnf install -y intel-oneapi-compiler-dpcpp-cpp-<exact version>`.
- Source `/opt/intel/oneapi/compiler/<version>/env/vars.sh` between
  `set +u` and `set -u`: the script reads unset variables. Its warning about
  UMF/dependencies is harmless for a host C++ build.
- Record `icpx --version`, `rpm -qa "intel-oneapi*"` and the license/redist
  inventory as evidence.
- Compile with `CC=icx CXX=icpx`, `-march=x86-64`, `-fp-model=precise`,
  `-static-intel` (no Intel runtime is shipped or required), and
  `-ffile-prefix-map=` for every source and work root.

## Python, dependencies and build

- Use `/opt/python/cp312-cp312/bin/python` (it carries the CPython headers),
  create a venv, and pin every build tool by exact version (build, auditwheel,
  patchelf, scikit-build-core, cmake, ninja). Save `pip freeze`.
- Install the exact fork SDK wheels named in `pyproject.toml` and the
  matching `mkl`/`mkl-devel` from PyPI; link MKL dynamically through
  `mkl_rt` (LP64, sequential); never bundle MKL.
- Threads during build and tests: `OMP_NUM_THREADS=MKL_NUM_THREADS=1`,
  `MKL_INTERFACE_LAYER=LP64`, `MKL_THREADING_LAYER=SEQUENTIAL`.

### Radia wheel lane

- Use the fork lane's pinned image. Install Intel RPM
  `intel-oneapi-compiler-dpcpp-cpp-2026.1-2026.1.1-325` and require the
  recorded compiler banner to match 2026.1.1.
- Radia's CMake requests CPython Development.Embed. Build with the
  container distribution's `python3.12-devel` and matching
  `python3.12-pip` environment. Use the image CPython at
  `/opt/python/cp312-cp312/bin/python` for the separate acceptance venv.
  Record the distro interpreter, development and library RPMs.
- Run `tools/build_linux.py --profile t1-deploy-intel`. Use the fork
  `build==1.6.1`, `cmake==3.31.10`, `ninja==1.13.2`,
  `auditwheel==6.8.2`, and `patchelf==0.19.3.0` pins with
  `pybind11==3.0.2`, `nanobind==3.1.0` and `mkl-devel==2026.2.2`. When only the
  versioned MKL shared object is installed, the build environment supplies
  the unversioned linker symlink. Preserve the exact fork SDK wheel lock.
- Rewrite native RUNPATH entries to wheel-relative dependency paths and
  retire the build venv before testing. The acceptance venv resolves and
  verifies its own runtime dependencies.

## Repair and audit

- `auditwheel repair --plat manylinux_2_28_x86_64` and exclude every shared
  library another wheel provides (`libmkl_*`, `libiomp5.so`, the Netgen and
  NGSolve libraries, `libTK*`), so they resolve from their own wheels.
- Save `auditwheel show` for every wheel, fail if a wheel contains
  `libpython*.so` or any CUDA library, and write `wheels.sha256`.

## Test the exact wheel

- Fresh venv from the same CPython, install the repaired wheel with its PyPI
  dependencies, `pip check`, import with `-I` from an empty directory and
  confirm the module path is inside that venv.
- Install `wheel==0.48.0` as a test dependency in the acceptance venv. The CPU
  repack contract invokes `python -m wheel pack` in that interpreter.
- Run the same suite selection as the Windows lane, then the adopted
  validation entry when the lane is a release candidate. Upload JSON results
  with the wheel hash and source SHA.
- For the H-matrix exactness investigation, `diagnose_test` selects only the
  authorized pytest node after the usual build, repair and installed-wheel
  audit. Run each environment variant in a fresh process, record the baseline
  and overrides, and retain CPU flags, MKL GEMM output and comparison counts.
  Leave optional validation off. Upload diagnostic evidence without a wheel
  artifact or qualification receipt.

## Before dispatching

- Docker is not on the build host. Front-load by running the checked-in
  script's logic locally: `bash -n`, shellcheck if available, a mocked
  toolchain for argument and CPU sizing logic, and the Python test of any
  helper. Then dispatch once.
- After any failed hosted run, add the cause and the fix to "Failure
  history" below in the same change that fixes it. Two red runs of the same
  lane without a local reproduction in between are a stop.

## Failure history

- Docker `--cpus` was set above the hosted runner's CPU count; the job failed
  before compiling. Size from `nproc`.
- The job ended a few seconds after the compiler banner with no message: the
  step did not tee its output or trap errors. Log the step and trap ERR.
- The silent exit after the compiler banner was a version mismatch: the
  Intel repository supplied 2026.1.1 while the script required 2026.1.0.
  Pin and verify the same patch version and test the banner guard locally.
- The wheel built and audited, then one packaging-policy test failed with
  "No module named wheel": it repacks the wheel, and the acceptance venv
  installed pytest but not `wheel`. Install the same test tools as the
  Windows lane; diff the two lanes' test-tool lists before dispatching.
- IH CLI subprocess tests prepended the source tree to `PYTHONPATH`, so
  they loaded CMake's in-tree extension and its unrepaired dependencies.
  In installed-wheel mode use isolated Python and invoke the packaged
  modules with `-m`. The checkout build remains available to source tests.
- The configured H-matrix pruning test differed only on Linux in the
  observed builds. Capture the four comparisons and the MKL environment
  matrix in hosted diagnostic mode before changing the operator or its
  compiler settings. The approved active-output comparison is a relative
  row norm of at most `1e-12`. Inactive zeros, masking of dirty input, and
  explicit full mode must still compare exactly.
