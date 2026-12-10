# CPU CI and GPU validation

GitHub-hosted Windows CPU jobs use `windows-2022` and Python 3.12.
Native builds require Visual Studio 2022 and MSVC 14.44 and record the
compiler version in the Actions job summary.

| Work | Execution |
| --- | --- |
| Python CPU development and focused checks | Windows build host |
| Windows CPU wheel, native tests and release suite | GitHub-hosted Windows |
| CUDA compile and link check for `sm_80` using MATLAB-bundled CUDA 12.8 | Windows build host |
| Linux x86 CPU checks and 16-thread Intel/MKL benchmark | Supercomputer x86 CPU partition, outside CI |
| Linux GPU development, validation and timing | Supercomputer GB200 partition, outside CI |

The Windows compile check does not run GPU code, create a CUDA context
or load NVIDIA runtime libraries. Windows wheels carry the CPU payload.
Cubit-dependent converter checks run before converter pushes on the licensed
build host.

Simulink hosted CI runs Python contracts. CPU MEX qualification and toolbox
publication wait for the Simulink phase. The CUDA MEX release route is paused; the build host runs only small CUDA MEX agreement tests.
