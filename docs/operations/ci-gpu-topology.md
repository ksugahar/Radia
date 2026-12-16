# CPU CI and GPU validation

GitHub-hosted Windows CPU jobs use `windows-2022` and Python 3.12.
Native builds require Visual Studio 2022 and MSVC 14.44 and record the
compiler version in the Actions job summary.

| Work | Execution |
| --- | --- |
| Python CPU development and focused checks | Windows build host |
| Windows CPU wheel, native tests and release suite | GitHub-hosted Windows |
| CUDA compile checks, CPU/GPU agreement and radia-gpu qualification | Windows build host workstation GPU, including the GPU agreement CI lane |
| Linux x86 CPU checks | GitHub-hosted manylinux CI |
| Linux GPU development, validation and timing | Supercomputer GB200 partition, outside CI (suspended) |

The Windows job links the workstation target and runs small agreement cases. It starts on main pushes that touch CUDA agreement inputs or by manual dispatch.
The data-center and GB200 targets are compile-only. radia-gpu release notes may
show workstation-GPU timings of GPU variants against each other; GPU speed is
never compared with the CPU there.
Cubit-dependent converter checks run before converter pushes on the licensed
build host.

Simulink hosted CI runs Python contracts. The CPU MEX toolbox is qualified in
the build host's MATLAB against the published radia wheel and released as a
GitHub Release. The CUDA MEX release route is paused; the build host runs only small CUDA MEX agreement tests.
