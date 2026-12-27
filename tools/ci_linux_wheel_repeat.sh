#!/usr/bin/env bash
# Repeat the solver and native-field tests of the Linux wheel lane on a built wheel.
# Usage: ci_linux_wheel_repeat.sh SOURCE WHEELHOUSE EVIDENCE
set -Eeuo pipefail
if [[ ${1:-} != --container ]]; then
    source=$(realpath "$1"); wheelhouse=$(realpath "$2"); evidence=$(realpath "$3")
    script=$(realpath "$0")
    sha256sum "$wheelhouse"/*.whl | tee "$evidence/wheel.sha256"
    image=$(sed -n 's/^ *image=\(quay.io.*\)$/\1/p' "$source/tools/ci_linux_cpu_wheel.sh")
    docker run --rm -v "$source:/source" -v "$wheelhouse:/wheelhouse:ro" -v "$evidence:/evidence" \
        -v "$script:/repeat.sh:ro" -w /source "$image" bash /repeat.sh --container 2>&1 | tee "$evidence/runner.log"
    exit
fi
git config --global --add safe.directory /source
/opt/python/cp312-cp312/bin/python -m venv /test-env
export PATH="/test-env/bin:$PATH" PYTHONDONTWRITEBYTECODE=1
export MKL_THREADING_LAYER=SEQUENTIAL MKL_INTERFACE_LAYER=LP64
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NGS_NUM_THREADS=1 MKL_NUM_THREADS=1
python tools/ci_fork_wheels.py install
extras=$(python -c "import tomllib; print(*tomllib.load(open('pyproject.toml', 'rb'))['project']['optional-dependencies']['build123d'])")
python -I -m pip install --only-binary=:all: /wheelhouse/*.whl
# shellcheck disable=SC2086
python -I -m pip install --only-binary=:all: pytest pytest-xdist==3.8.0 wheel==0.48.0 'setuptools>=77' $extras
python -m pip freeze > /evidence/freeze.txt
export RADIA_TEST_INSTALLED_WHEEL=1 RADIA_STANDALONE_TESTS=1 RADIA_VALIDATION_HOST_ROLE=cpu_validation
export RADIA_TESTS_ALLOW_PARTIAL=0 RADIA_TEST_NGSOLVE_THREADS=1
result=0
for pass in 1 2; do
    for profile in solver-numerics native-field; do
        python tools/run_test_tier.py --profile "$profile" --workers 4 --verbose \
            --junitxml "/evidence/$profile-$pass.xml" || result=1
    done
done
exit "$result"
