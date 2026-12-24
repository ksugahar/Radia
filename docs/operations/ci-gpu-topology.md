# CPU CI and GPU validation

GitHub-hosted Windows CPU jobs use `windows-2022` and Python 3.12.
Native builds require Visual Studio 2022 and MSVC 14.44 and record the
compiler version in the Actions job summary.

| Work | Execution |
| --- | --- |
| Python CPU development and focused checks | Windows build host |
| Windows bundled wheel, native tests and release suite | GitHub-hosted Windows |
| CUDA compile checks, CPU/GPU agreement and Windows bundled wheel qualification | Windows build host workstation GPU, including the GPU agreement CI lane |
| Linux x86 CPU checks | Flow2 Type I for development and GitHub-hosted manylinux CI for wheel qualification |
| Linux GPU development, validation and timing | Wisteria-A (Linux x86_64, A100 sm_80), planned outside CI, pending access approval |

The Windows job links the workstation target and runs small agreement cases. It starts on main pushes that touch CUDA agreement inputs or by manual dispatch.
Starting with 5.8.0, install `radia[gpu]` to add the pinned NVIDIA runtime to
the bundled Windows wheel. CPU use needs no NVIDIA packages. The wheel carries
sm_75 native code and PTX. GPU execution was tested on sm_75. Newer GPUs compile
PTX on first use, which can take many minutes for HDiv-MMM.

The sm_80 and sm_100 targets are compile-only on the build host. Radia release notes may
show workstation-GPU timings of GPU variants against each other; GPU speed is
never compared with the CPU there.
Cubit-dependent converter checks run before converter pushes on the licensed
build host.

Simulink hosted CI runs Python contracts. The CPU MEX toolbox is qualified in
the build host's MATLAB against the published radia wheel and released as a
GitHub Release. The CUDA MEX release route is paused; the build host runs only small CUDA MEX agreement tests.
