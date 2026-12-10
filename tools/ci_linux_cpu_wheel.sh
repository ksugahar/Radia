#!/usr/bin/env bash
# Run the Linux CPU release lane inside the same glibc baseline as the fork SDK.
set -Eeuo pipefail

if [[ ${1:-} != --container ]]; then
    work=${RUNNER_TEMP:?}/radia-linux
    mkdir -p "$work/evidence"
    image=quay.io/pypa/manylinux_2_28_x86_64@sha256:0f9ea13290d1f6b5c77cffbade29e127b0b1905a240afa4d79a18f5276c1a08d
    docker pull "$image"
    docker image inspect "$image" --format '{{index .RepoDigests 0}}' > "$work/evidence/image.txt"
    image_id=$(docker image inspect "$image" --format '{{.Id}}')
    cpus=$(nproc)
    if (( cpus > 8 )); then cpus=8; fi
    docker run --rm --pull=never --cpus="$cpus" -v "$PWD:/source" -v "$work:/job" \
        -w /source -e GITHUB_SHA -e GITHUB_RUN_ID -e GITHUB_RUN_ATTEMPT \
        -e INTEL_COMPILER_PACKAGE -e RUN_VALIDATION_TESTS -e RUN_SLOW_TESTS -e RUN_ADOPTED_VALIDATION \
        "$image_id" bash tools/ci_linux_cpu_wheel.sh --container 2>&1 | tee "$work/evidence/runner.log"
    exit
fi

git config --global --add safe.directory /source
cat > /etc/yum.repos.d/oneapi.repo <<'EOF'
[oneAPI]
name=Intel oneAPI
baseurl=https://yum.repos.intel.com/oneapi
enabled=1
gpgcheck=1
repo_gpgcheck=1
gpgkey=https://yum.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB
EOF
dnf install -y "${INTEL_COMPILER_PACKAGE:?}" python3.12-devel python3.12-pip
rpm -qa 'intel-oneapi*' | sort > /job/evidence/intel-packages.txt
set +u
source /opt/intel/oneapi/compiler/2026.1/env/vars.sh
set -u
icpx --version | tee /job/evidence/compiler.txt
grep -E '2026\.1\.0([[:space:].]|$)' /job/evidence/compiler.txt

# CMake requires Development.Embed. The distro interpreter, headers and
# libpython come from the same RPM build and share the container ABI baseline.
rpm -q python3.12 python3.12-devel python3.12-libs > /job/evidence/python-build.txt
/usr/bin/python3.12 -m venv /job/build-env
py=/job/build-env/bin/python
export PATH="/job/build-env/bin:$PATH"
export MKLROOT=/job/build-env MKL_THREADING_LAYER=SEQUENTIAL MKL_INTERFACE_LAYER=LP64
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NGS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CFLAGS="-march=x86-64 -fp-model=precise -ffile-prefix-map=/source=."
export CXXFLAGS="$CFLAGS"
"$py" tools/ci_fork_wheels.py install
"$py" -m pip install --only-binary=:all: 'mkl-devel==2026.2.2' 'pybind11==3.0.2' \
    'setuptools>=77' build wheel cmake ninja auditwheel==6.8.2 patchelf==0.19.3.0
"$py" tools/ci_linux_cpu_wheel.py install-deps
"$py" -m pip freeze > /job/evidence/build-freeze.txt
export LD_LIBRARY_PATH="/job/build-env/lib:${LD_LIBRARY_PATH:-}"
# The MKL development wheel installs the versioned shared library.
if [[ ! -e $MKLROOT/lib/libmkl_rt.so ]]; then
    ln -s libmkl_rt.so.3 "$MKLROOT/lib/libmkl_rt.so"
fi
"$py" tools/build_linux.py --profile t1-deploy-intel --jobs "$(nproc | awk '{print ($1 < 8 ? $1 : 8)}')" \
    --build-dir /job/native --require-clean-source
cp /job/native/linux-build.json /job/evidence/
"$py" tools/ci_linux_cpu_wheel.py repair

# Make stale absolute build-environment paths fail during acceptance.
mv /job/build-env /job/build-env-retired
unset LD_LIBRARY_PATH LIBRARY_PATH PYTHONPATH CMAKE_PREFIX_PATH MKLROOT
/opt/python/cp312-cp312/bin/python -m venv /job/test-env
export PATH="/job/test-env/bin:$PATH"
py=/job/test-env/bin/python
"$py" tools/ci_fork_wheels.py install
"$py" tools/ci_linux_cpu_wheel.py test
