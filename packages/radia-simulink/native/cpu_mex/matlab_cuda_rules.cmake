# MATLAB bundles cudart.lib but not cudadevrt.lib.
set(CMAKE_CUDA_RUNTIME_LIBRARY_LINK_OPTIONS_SHARED cudart.lib)
