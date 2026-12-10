---
name: flow2-build
description: Build and test Radia and its Netgen/NGSolve fork SDK on the Flow2 supercomputer (Nagoya University), Type I (x86_64 CPU, Intel icx/icpx + pip MKL) or Type II (aarch64 Grace + GB200, GCC + nvcc + NVPL). Use for Flow2 lab wheels; for other Linux sites start from linux-build.
---

# Build Radia on Flow2

Flow2 is a shared facility. This skill records the route that worked at
v5.5.0. Read [linux-build](../linux-build/SKILL.md) first for the general
Linux rules. Keep accounts, job IDs, job roots and evidence private.

Radia publishes no Linux wheel. The wheels built here are `linux_*` wheels for
Flow2 users only, built from the release tag that passed the Windows release
gate. Flow2 is not a CI or release-gate host.

## Common

- Start from a release tag. Stage it as a `git bundle` and check
  `git rev-parse HEAD` equals the tag commit in the job. Keep the checkout clean,
  so `build_linux.py --require-clean-source` writes `.so.build.json` sidecars.
- Compute nodes are offline. Use `pip download` on a login node, hash every file,
  and install in the job with `--no-index --require-hashes --no-deps`, then
  `pip check`.
- Use `/usr/bin/python3.12 -m venv` in each job, with one thread per process
  (`OMP_NUM_THREADS=1`, `NGS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` or
  `NVPL_BLAS_NUM_THREADS=1`) and explicit `taskset` binding.
- Each job writes `phase=` and `exit_code=` to a terminal file from an
  `EXIT` trap. Write that file with an absolute path, because later steps `cd`.
- Run `qstat -Q` first and prefer an idle short queue for correctness runs.
  Do not tune performance in a crowded queue.
- Builds and correctness suites go to the debug queues first: `t1-debug`
  (Type I, up to a full node, 1 h) and `t2-debug` (Type II, up to 4 GB200
  GPUs, 1 h). Both allow one running job per user. The share queues can hold
  a job for many hours (seen 2026-12-07: a forecast start moved overnight, so
  queued share jobs were withdrawn and resubmitted to the debug queue). Split
  work that cannot finish in 1 h (build, then suite) into chained jobs.
- `t1-share` is usually too crowded for builds or correctness suites; on
  Type I use `t1-debug`, and `t1-single` only for long independent runs.
- Build trials and recipe experiments go to `t2-mig` first (many jobs,
  long walltime); keep `t2-debug` for GB200 GPU tests.
- Compilers per type: Type I builds use Intel icx/icpx with pip MKL; Type II
  builds use GCC with nvcc and NVPL. Windows product builds use MSVC. For
  user-ordered large upstream changes, use GCC on Type I or Clang on Type II
  for compatibility builds only. These builds are excluded from distribution.
- Source transfer to offline compute nodes: a `git bundle` made from a shallow
  clone can omit parents that a regular clone needs. Stage either a full
  bundle or an archive of the shallow clone that keeps its `.git/shallow`
  boundary, and check connectivity (`git fsck --connectivity-only`) before
  submitting. Check the tree out fresh on Linux: a worktree first written on
  Windows keeps CRLF and fails exact version checks. Put a submodule checkout
  at the gitlink path itself (not inside a placeholder directory), then check
  its SHA against the parent's gitlink.

## Fork SDK pair (Netgen + NGSolve)

- Netgen and NGSolve wheels ship as a matched pair with the same version
  (for example both `6.2.2608.post2003`). The NGSolve wheel pins the exact
  Netgen version in `Requires-Dist`, and Radia's SDK guard accepts only listed
  pairs. When NGSolve's version advances, move Netgen's version and the
  NGSolve gitlink with it; never rebuild one side alone or widen the guard to a
  mixed pair.
- Netgen reads its version from `pyproject.toml`; NGSolve derives the Netgen
  requirement from the installed Netgen wheel. Check the built NGSolve
  wheel's `Requires-Dist` before installing it anywhere.
- After installing the wheels in a fresh venv, NGSolve's JIT launcher finds
  the C++ compiler by name. With Intel, set `NGSOLVE_JIT_CXX` to the icpx path
  and `NGSOLVE_JIT_GCC_TOOLCHAIN` to the GCC toolset root used for the build,
  then run a JIT smoke test.

## Type I (x86_64 CPU)

The Intel product recipe uses `--profile t1-deploy-intel`, the x86_64 default,
with the released matching fork wheels. For a user-ordered compatibility
build, explicitly select `--profile t1-gcc-test` with GCC 14 and its libstdc++,
a separate build directory, matching fork wheels, the baseline x86_64 target
and no CUDA architecture. Use the same LP64 oneMKL settings and run the
CPU tiers below.

- Queue `t1-debug`: a whole node (384 CPUs), 1 h, one running job per user.
  Request `-l node=1`. Chain build and test with `-W depend=afterok:<build>`.
- Toolchain: `module load oneapi/2026.1.0`, `CC=icx CXX=icpx`, and
  `CFLAGS=CXXFLAGS=--gcc-toolchain=/opt/rh/gcc-toolset-14/root/usr` for a C++20
  libstdc++. Prepend `$MKLROOT/lib` and the toolset `lib64` to
  `LD_LIBRARY_PATH`. Set `MKL_THREADING_LAYER=SEQUENTIAL` and
  `MKL_INTERFACE_LAYER=LP64`.
- SDK: use the PyPI fork wheels pinned in `pyproject.toml`
  (`ngsolve-radia`, `netgen-mesher-radia`, manylinux x86_64). A Flow2 rebuild of
  the same fork source carries a local version label and fails `pip check`
  against Radia's x86_64 `Requires-Dist`.
- `pip download` needs every tag from `manylinux_2_17` to `manylinux_2_34`
  (`netgen-occt` ships only `manylinux2014`). Add `intel-cmplr-lib-rt`, `mkl`,
  the build tools (`setuptools`, `wheel`, `build`, `cmake`, `ninja`,
  `pybind11`) and the test tools the tiers import.
- Build: `python tools/build_linux.py --profile t1-deploy-intel --build-dir <job>/build-mkl
  --jobs 16 --require-clean-source`, then
  `python -m build --wheel --no-isolation --outdir <job>/wheel <checkout>`.
- The modules keep the build venv's absolute RUNPATH. Before distribution, rewrite
  each `radia/*.so` to `$ORIGIN/../netgen_mesher.libs:$ORIGIN/../../..` (the second
  entry finds the `mkl` and Intel runtime wheels in the venv `lib`), with `patchelf`
  from its PyPI wheel, rebuild `RECORD`, and record old and new hashes.
- When qualifying a rebuilt NGSolve SDK, stage optional solver dependencies
  as hash-verified source inputs for offline compute jobs. For native tests
  that link to the Python-enabled SDK, use the embedding library matching
  the job's CPython version in the test executable link. Keep the wheel link
  options separate from the executable link options.
- When an offline Netgen wheel build finds only system Zlib headers, build
  the upstream-pinned Zlib release as a static PIC library in the job's
  scratch directory. Pass its SDK to CMake as `ZLIB_ROOT` and verify the
  resolved library in the CMake cache.

## Type II (aarch64 Grace + GB200)

- Build on `t2-debug` (full GB200, 1 h, one running job per user) or
  `t2-mig` (1 MIG slice, up to 48 h, many jobs per user; set the walltime,
  the default is 1 h). `t2-dev` (1 MIG slice, 4 CPUs, 31 GB, 1 h) is the
  fallback. GPU acceptance and timing need a full GB200, never a MIG slice. `select`/`ncpus` options are rejected. Run GPU acceptance on a
  full GB200 queue (`-l gpu=1`), never on the MIG slice.
- Toolchain: GCC 14 and its libstdc++,
  `CFLAGS=CXXFLAGS=-march=armv8.3-a` for the CPU build only, NVPL from the site
  NVHPC 26.5 (`NVPL_ROOT=.../math_libs/nvpl`), and CUDA 12.8 from the site
  (`CUDAToolkit_ROOT`, every nested CMake configure needs it). Use this
  toolchain for the GB200 product build.
  When rebuilding the fork SDK from source, pass -march=armv8.3-a to the
  host C++ compiler in both Netgen and NGSolve. The installed Netgen SIMD
  headers use ARMv8.3 complex intrinsics, so an NGSolve build that omits the
  host target can fail with a target option mismatch. Keep the CUDA target
  architecture separate.
  For a matched stock/fork SDK comparison, use the same approved host
  compiler for both pairs. Stock Netgen at 40e98901 calls
  `__builtin_shufflevector` in ARM64 `SwapPairs`; GCC 11 cannot compile it
  and GCC 12 or later provides this builtin. The fork's 9584e1b0 uses
  `vextq_f64` and is a candidate for an upstream portability patch.
  Before using a newer approved host GCC, compile an sm_100 probe with CUDA
  12.8 and that exact compiler. Record both versions and keep the toolkit's
  normal compiler-version check enabled.
- SDK: use the matched aarch64 Netgen and NGSolve fork wheels built from
  the released fork SHAs. These wheels are for internal lab use only.
  Set the OpenCascade prefix on `CMAKE_PREFIX_PATH` and `LD_LIBRARY_PATH`,
  and install the pinned `nvidia-*-cu12` runtime wheels. Pass the wheel lock
  for the matched pair to `build_python_gpu.py --linux-fork-lock`.
- Request a full node on `t2-debug` with `-l node=1`; it rejects `gpu=4`.
- Two host compilers in one GPU build: nvcc keeps its approved GCC 11.5 host
  compiler, but the NGSolve-linked host wrapper must use the SDK's GCC 14,
  because the SDK exports GCC 14-only flags (for example `-mearly-ra=none`)
  that GCC 11.5 rejects. Select GCC 14 for that wrapper only, in a job-local
  CMake toolchain file, and record both compiler versions.
- `build_python_gpu.py` reads the pinned CUDA runtime from
  `importlib.metadata.requires("radia")`. Install Radia's package metadata in
  the job venv (an editable install of the unchanged checkout, after the CPU
  build) before the GPU build; an importable source tree alone has none.
- Build: `build_linux.py --profile t2-gb200
  --jobs 2`, then `build_python_gpu.py --architectures 100`, verify the GPU
  payload with `tools/python_gpu_payload.py`, then `python -m build --wheel`.
- Before installing the wheel anywhere else, rewrite each module's RPATH from
  the build venv's absolute paths to `$ORIGIN/../...`, repack, and check `ldd`
  for `not found` or build-venv paths.
- Acceptance: `validation_test/hdiv_cuda/run_installed.py` against the
  installed wheel, with the Flow2 SDK identity, on one GB200.

## Tests and failures

- `tests/conftest.py` puts the checkout `src` first, so tiers test the build
  tree. Check the installed wheel separately: import with `-I` from an empty
  directory and confirm `radia.__file__` is inside the test venv. Rename every
  build venv first: while it exists, a stale absolute RUNPATH still resolves and
  the check passes falsely. Also import `netgen.occ` and mesh a small OCC box.
- Run `tools/run_test_tier.py` profiles `native-smoke`, `sparsesolv`,
  `solver-heavy` and `solver-numerics`. Subprocess tests need the checkout `src`
  on `PYTHONPATH`. `radia-simulink` is a later, Windows-only step: do not add
  its source to a Linux radia run. A radia test that needs it is a defect to
  report.
- The tiers also need `OCP` (`cadquery-ocp`, STEP CAD), `mcp` and `trimesh` in
  the test closure. Without `OCP` the fin-PRIMA, IH-golden and STEP tests fail
  instead of skipping.
- Known Linux-only failures at v5.5.0 (Type I, fixed forward on `main`, not in
  the tag): `tests/test_radia.py` imports `codecs` only on Windows; the
  `prolate_named.vol` fixture is stored with CRLF line endings; the A-phi eddy
  route at that tag requested an inverse absent from the fork SDK; axisymmetric
  eddy meshes come out curved; several exact or near-round-off contracts differ
  from Windows. Expect these, report new ones, and never loosen a tolerance
  to pass.
- Record every failure (run, symptom, cause, owner) in the project's private
  failure ledger, and fold portable lessons back into this skill.

For a GB200 speed claim, follow the same-node 16-core Grace procedure in
[GPU pre-qualification](../gpu-prequalification/SKILL.md).
