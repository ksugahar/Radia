---
name: gpu-prequalification
description: Plan and verify bounded workstation CUDA agreement and predict Wisteria-A kernel and end-to-end runtime before scheduling performance runs.
---

# GPU pre-qualification and performance prediction

Use [build](../build/SKILL.md) for the Windows environment,
[linux-gpu-build](../linux-gpu-build/SKILL.md) for historical Linux build context, and
[release-quad](../release-quad/SKILL.md) for release evidence.

## Build host while Wisteria-A access approval is pending

1. Use an owned clean checkout, an isolated venv, and a matching Netgen/NGSolve
   SDK. Install the exact pinned pip CUDA libraries and Radia metadata in the
   venv. Prepare the MSVC 14.44 environment and the MATLAB-bundled CUDA 12.8
   toolkit. Keep toolkit headers and compiler separate from the runtime DLLs.
2. Run the impact-selected CPU checks and build selected Python CUDA components
   for the selected workstation architecture (currently sm_75), sm_80 and
   sm_100. Use sm_100 only as a compile check. Run the existing small agreement fixtures on the
   workstation GPU, using the existing limits and explicit backend selection.
   Serialize GPU use and keep the build, compiler, artifact, device, driver and
   test receipts. Durations in this gate are diagnostics. After access approval and toolchain
   qualification, build the Wisteria-A runtime artifact.
3. After access approval, rehearse each staged Wisteria-A job on the build host before dispatch. Use its
   exact source SHA, Python entry point and pinned inputs. Where the staged
   size exceeds the workstation budget, use the smallest committed fixture
   on the same code path. Check Linux-only steps statically, including shell
   syntax, staged input hashes and resource settings. Record the result,
   source identity and evidence hash in the batch plan. A source or staged
   input change requires rechecking the affected rehearsal.
4. After access approval, use the gate's result JSON when selecting the remaining Wisteria-A cases. A
   skipped fixture or an unavailable workstation component leaves a gap in
   qualification. The MATLAB package owns its CPU MEX and small CUDA MEX checks.

Run the gate from the owned checkout, inside the isolated environment.
Use an exact-source admission record and its independently recorded digest.
The optional GPU agreement workflow creates its own venv and uses the private
shared lock binding. Set `--workstation-arch` to match the installed device.
The current workstation GPU's slow FP64 makes its timings unsuitable for Wisteria-A
speed claims and for any comparison with CPU. Once access is approved, use it for GPU-only tuning timings:
variants of the same GPU route against each other (launch configuration, memory
layout, transfers, occupancy, fusion). After access approval, confirm FP64-bound conclusions on Wisteria-A,
which stays the only place for claim timings against the node CPU 16-core bar.

```powershell
python tools/prequalify_workstation_gpu.py --matlab-root <MATLAB> --host-compiler <CL> --admission <JSON> --admission-sha256 <HASH> --output <NEW_DIRECTORY> --gpu-lock <SHARED_LOCK> --component _hdiv_cuda --cpu-test tests/test_gpu_sparse_entry.py
```

## Estimate Wisteria-A runtime

Use the target A100's verified FP64 and memory bandwidth specifications and
the workload's operation and byte counts to estimate kernel time. Include
setup and transfers in the end-to-end estimate. Confirm the toolchain and
allocation details after access approval and validate estimates with measured runs.

## Plan Wisteria-A runs after access approval

- Check host source assembly and data packing independently. A serial source
  assembly bottleneck can swamp a device gain. Include the host assembly in
  an end-to-end claim and track whether the code reuses the prepared source.
- Bind reusable build artifacts to the exact source, compiler, SDK, runtime
  and GPU architecture. Follow the Linux build instructions for runtime
  loading and wheel relocation. Confirm the relocated artifact in a fresh
  environment where the build paths cannot resolve.
- Batch compatible cases with one job in flight. Use short development
  allocations for correctness and a full device for comparable
  timing. Group by compatible build identity and recover phase outputs
  independently. For each Wisteria-A speed claim, measure the same inputs and timing
  boundary on 16 CPU cores on that node in the same job.
