# CPU CI and GPU validation

GitHub-hosted Windows CPU jobs use `windows-2022` and Python 3.12.
Native builds require Visual Studio 2022 and MSVC 14.44 and record the
compiler version in the Actions job summary.

| Work | Execution |
| --- | --- |
| Python CPU development and focused checks | Windows build host |
| Windows CPU wheel, native tests and release suite | GitHub-hosted Windows |
| CUDA compile checks and small CPU/GPU agreement | Windows build host, including the optional GPU agreement CI lane |
| Linux x86 CPU checks | Supercomputer x86 CPU partition, outside CI |
| Linux GPU development, validation and timing | Supercomputer GB200 partition, outside CI |

The Windows job links the workstation target and runs small agreement cases. It starts on main pushes that touch CUDA agreement inputs or by manual dispatch.
The data-center and GB200 targets are compile-only. Windows wheels carry the CPU payload.
The GPU speed comparison uses 16 Grace CPU cores on the same GB200 node,
with identical inputs and both routes measured in one job.
Cubit-dependent converter checks run before converter pushes on the licensed
build host.

Simulink hosted CI runs Python contracts. CPU MEX qualification and toolbox
publication wait for the Simulink phase. The CUDA MEX release route is paused; the build host runs only small CUDA MEX agreement tests.
