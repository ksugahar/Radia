---
name: gpu-prequalification
description: Plan and verify bounded workstation CUDA agreement and predict GB200 kernel and end-to-end runtime before scheduling performance runs.
---

# GPU pre-qualification and performance prediction

Use [build](../build/SKILL.md) for the Windows environment,
[linux-gpu-build](../linux-gpu-build/SKILL.md) for the aarch64 GPU build, and
[release-quad](../release-quad/SKILL.md) for release evidence.

## Build host before GB200

1. Use an owned clean checkout, an isolated venv, and a matching Netgen/NGSolve
   SDK. Install the exact pinned pip CUDA libraries and Radia metadata in the
   venv. Prepare the MSVC 14.44 environment and the MATLAB-bundled CUDA 12.8
   toolkit. Keep toolkit headers and compiler separate from the runtime DLLs.
2. Run the impact-selected CPU checks and build selected Python CUDA components
   for the selected workstation architecture (currently sm_75), sm_80 and
   sm_100. Use sm_100 only as a compile check. Run the existing small agreement fixtures on the
   workstation GPU, using the existing limits and explicit backend selection.
   Serialize GPU use and keep the build, compiler, artifact, device, driver and
   test receipts. Durations in this gate are diagnostics. Build the GB200 runtime artifact through the aarch64 recipe.
3. Rehearse each staged Flow2 job on the build host before dispatch. Use its
   exact source SHA, Python entry point and pinned inputs. Where the staged
   size exceeds the workstation budget, use the smallest committed fixture
   on the same code path. Check Linux-only steps statically, including shell
   syntax, staged input hashes and resource settings. Record the result,
   source identity and evidence hash in the batch plan. A source or staged
   input change requires rechecking the affected rehearsal.
4. Use the gate's result JSON when selecting the remaining GB200 cases. A
   skipped fixture or an unavailable workstation component leaves a gap in
   qualification. The MATLAB package owns its CPU MEX and small CUDA MEX checks.

Run the gate from the owned checkout, inside the isolated environment.
Use an exact-source admission record and its independently recorded digest.
The optional GPU agreement workflow creates its own venv and uses the private
shared lock binding. Set `--workstation-arch` to match the installed device.
The current workstation GPU's slow FP64 makes its timings unsuitable for GB200
speed claims and for any comparison with CPU. Use it for GPU-only tuning timings:
variants of the same GPU route against each other (launch configuration, memory
layout, transfers, occupancy, fusion). Confirm FP64-bound conclusions on GB200,
which stays the only place for claim timings against the Grace 16-core bar.

```powershell
python tools/prequalify_workstation_gpu.py --matlab-root <MATLAB> --host-compiler <CL> --admission <JSON> --admission-sha256 <HASH> --output <NEW_DIRECTORY> --gpu-lock <SHARED_LOCK> --component _hdiv_cuda --cpu-test tests/test_gpu_sparse_entry.py
```

## Predict GB200 kernel time

- Count operations per launch for the actual problem dimensions and algorithm.
  Count FP64 fused multiply-add as two operations and express complex work in
  real operations. Record FP32, scalar FP64 and tensor operations separately.
  Count loads and stores at the bottleneck memory level. If only logical bytes
  are known, report a range for cache reuse and duplication.
- For each launch use `max(FLOPs / effective_rate, bytes / effective_bandwidth)`,
  and add launch and synchronization cost that lies on the critical path.
  For mixed precision, account for each instruction class and its resource
  sharing. Account for host-to-device and device-to-host bytes separately,
  with transfer latency. Sum dependent phases, taking overlap only where a
  timeline or a demonstrated dependency schedule supports it.
- NVIDIA lists 16 TB/s HBM bandwidth for the two GPUs in one GB200 Superchip,
  or 8 TB/s per GPU. Its combined FP64/FP64 Tensor Core table entry does not
  establish a scalar FP64 denominator. Obtain the scalar rate for the exact
  device and clocks, or use a measured scalar rate and document the source.
  Keep MIG and full-device measurements separate.
  [NVIDIA GB200 specifications](https://www.nvidia.com/en-us/data-center/gb200-nvl72/)
- For the public CSR Jacobi-PCG fixture, one sparse matrix-vector action with
  190 nonzeros performs about 380 FP64 operations. Per nonzero, an FP64 value,
  32-bit column index and FP64 vector gather are up to 20 logical bytes,
  yielding 3,800 bytes before row pointers and output. At the 8 TB/s HBM
  ceiling the nonzero traffic term is 0.475 ns. The small fixture is for
  agreement. Launch and synchronization can dominate its end-to-end time.
- For an FP64 vector update on one million elements, the multiply and add
  give two million operations. Reading both inputs and writing one output
  streams 24 MB before cache or write-allocation effects. At 8 TB/s the
  memory floor is 3 microseconds. The compute floor exceeds that figure if
  scalar throughput is below 0.67 TFLOP/s. Use measured effective rates and
  launch costs to predict a real update.
- For the public direct-sum field experiment, multiply source triangles by
  target points to count pairs. Count the actual operations along each
  triangle branch, reporting transcendental functions separately. Compute
  bytes for source tile reads, point loads, partial sums and final writes.
  Compare the scalar FP64, special-function and HBM terms against a measured
  device kernel receipt for the same implementation. Include host geometry
  construction, source flattening, transfers and reduction in the entry
  prediction.

Record predicted and measured time, their ratio, the comparison boundary and
missing counters for each comparable receipt. Fit effective bandwidth,
throughput and launch cost on earlier comparable runs, then verify on a later
case. Keep prediction error diagnostic. Host wall time, kernel time and
scheduler wall time answer different questions.

## Spend GB200 time on unresolved questions

- Check host source assembly and data packing independently. A serial source
  assembly bottleneck can swamp a device gain. Include the host assembly in
  an end-to-end claim and track whether the code reuses the prepared source.
- Bind reusable build artifacts to the exact source, compiler, SDK, runtime
  and GPU architecture. Follow the Linux build instructions for runtime
  loading and wheel relocation. Confirm the relocated artifact in a fresh
  environment where the build paths cannot resolve.
- Batch compatible cases with one job in flight. Use short development
  allocations for correctness and a full GB200 device for comparable
  timing. Group by compatible build identity and recover phase outputs
  independently. For each GB200 speed claim, measure the same inputs and timing
  boundary on 16 Grace CPU cores on that node in the same job.
