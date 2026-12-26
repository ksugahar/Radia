# Third-party notices

See the component texts in LICENSE.

## Statically linked components

METIS 5.1.0 (PETSc package revision p12) provides graph partitioning for experimental HDDM.

> Copyright & License Notice
> ---------------------------
>
> Copyright 1995-2013, Regents of the University of Minnesota
>
> Licensed under the Apache License, Version 2.0 (the "License");
> you may not use this file except in compliance with the License.
> You may obtain a copy of the License at
>
> http://www.apache.org/licenses/LICENSE-2.0
>
> Unless required by applicable law or agreed to in writing, software
> distributed under the License is distributed on an "AS IS" BASIS,
> WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
> implied. See the License for the specific language governing
> permissions and limitations under the License.

The METIS file `libmetis/gklib.c` expands the sorting macro of
`GKlib/gk_mksort.h`, which comes from the GNU C Library. The HDDM extension
contains the resulting sorting functions under LGPL-2.1-or-later. The full
license text is in `src/cubit_to_netgen/LICENSE`. `src/ext/hddm/CMakeLists.txt`
names the METIS source archive and builds the extension from it.

> Copyright (C) 1991, 1992, 1996, 1997, 1999 Free Software Foundation, Inc.
> This file is part of the GNU C Library.
> Written by Douglas C. Schmidt (schmidt@ics.uci.edu).
>
> The GNU C Library is free software; you can redistribute it and/or
> modify it under the terms of the GNU Lesser General Public
> License as published by the Free Software Foundation; either
> version 2.1 of the License, or (at your option) any later version.
>
> The GNU C Library is distributed in the hope that it will be useful,
> but WITHOUT ANY WARRANTY; without even the implied warranty of
> MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
> Lesser General Public License for more details.
>
> You should have received a copy of the GNU Lesser General Public
> License along with the GNU C Library; if not, write to the Free
> Software Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
> 02111-1307 USA.

## External runtimes (not bundled)

| Dependency | License | Use |
| --- | --- | --- |
| NGSolve / Netgen | LGPL-2.1 | Dynamically linked, separately installed pip dependencies for finite elements and meshing. |
| NVIDIA CUDA runtime pip packages | NVIDIA EULA | Optional dependency runtimes (for example through PyTorch); never bundled. MATLAB mexcuda uses MATLAB's supplied toolkit. |
| Intel MKL | Intel Simplified Software License | Separate pip dependency for dense BLAS/LAPACK; never bundled. |
| Intel compiler runtime | Intel runtime license supplied with the dependency | Separately installed pip runtime for native dependencies; never bundled. |

Other Python dependencies are installed separately by pip, not copied into these
packages. Their installed distributions provide their own license texts.
Optional extras select the workflows below; development extras provide checks
and documentation tools. This inventory does not relicense dependencies.

## Declared Python dependencies

| Distribution | Dependency | Selected use / extra |
| --- | --- | --- |
| radia | h5py | runtime |
| radia | numpy | runtime |
| radia | scipy | runtime |
| radia | threadpoolctl | runtime |
| radia | mkl | runtime |
| radia | intel-cmplr-lib-rt | runtime |
| radia | ngsolve | runtime |
| radia | netgen-mesher | runtime |
| radia | optuna | optuna |
| radia | scikit-image | topopt-cad |
| radia | netCDF4 | topopt-cad |
| radia | fast-simplification | topopt-cad |
| radia | build123d | build123d |
| radia | xtrack | beam |
| radia | matplotlib | viz |
| radia | anywidget | docs |
| radia | jupyter | docs |
| radia | matplotlib | docs |
| radia | nbconvert | docs |
| radia | nbformat | docs |
| radia | torch | urn |
| radia | pytest | test |
| radia | pytest-cov | test |
| radia | setuptools | test |
| radia | pytest | dev |
| radia | pytest-cov | dev |
| radia | setuptools | dev |
| radia | matplotlib | dev |
| radia-mcp | mcp | runtime |
| radia-mcp | tomlkit | maintenance |
| radia-mcp | build123d | build123d |
| radia-mcp | numpy | cubit |
| radia-mcp | ngsolve | cubit |
| radia-mcp | netgen-mesher | cubit |
| radia-mcp | radia | cubit |
| radia-mcp | cadquery | cadquery |
| radia-mcp | gmsh | gmsh |
| radia-mcp | numpy | gmsh |
| radia-mcp | scipy | gmsh |
| radia-mcp | matplotlib | gmsh |
| radia-mcp | numpy | numeric |
| radia-mcp | scipy | numeric |
| radia-mcp | radia | shape-regeneration |
| radia-mcp | scipy | shape-regeneration |
| radia-mcp | gmsh | shape-regeneration |
| radia-mcp | youtube-transcript-api | youtube |
| radia-mcp | radia | radia |
| radia-mcp | scipy | radia |
| radia-mcp | chromadb | rag |
| radia-mcp | sentence-transformers | rag |
| radia-mcp | pymupdf | rag |
| radia-mcp | easyocr | ocr |
| radia-mcp | google-cloud-vision | ocr |
| radia-mcp | radia | urn |
| radia-mcp | eqnedit64 | equation |
| radia-mcp | markdown | md2html |
| radia-mcp | pymdown-extensions | md2html |
| radia-mcp | pymupdf | document |
| radia-mcp | python-pptx | document |
| radia-mcp | lxml | document |
| radia-mcp | Pillow | document |
| radia-mcp | opencv-python-headless | document |
| radia-mcp | matplotlib | document |
| radia-mcp | numpy | document |
| radia-mcp | requests | document |
| radia-mcp | edge-tts | document |
| radia-mcp | pywin32 | document |
| radia-mcp | radia-mcp | full |
| radia-optuna | optuna | upstream |
| radia-optuna | scipy | upstream |
| radia-optuna | torch | upstream |
| radia-optuna | scikit-learn | upstream |
| radia-optuna | cmaes | upstream |
| radia-optuna | build | test |
| radia-optuna | pytest | test |
| radia-optuna | wheel | test |
| radia-simulink | numpy | exchange |
| radia-simulink | h5py | exchange |
| radia-simulink | radia | coupling |
| radia-simulink | pytest | test |
| radia-simulink | build | test |
| radia-simulink | numpy | test |
| radia-simulink | h5py | test |
| radia-simulink | schemdraw | test |
| radia-simulink | mcp | test |
