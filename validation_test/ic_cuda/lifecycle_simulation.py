"""Single-GPU test-only mismatch regression; never installs a runtime."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


SOURCE = Path(__file__).resolve().parents[2] / 'packages/radia-simulink/native/radia_cuda_ic.cu'


def build(out, matlab_root, host_compiler):
    """Compile the test-only IC gateway without starting MATLAB."""
    out = Path(out).resolve()
    out.mkdir(parents=True, exist_ok=False)
    matlab_root = matlab_root.resolve()
    host_compiler = host_compiler.resolve().as_posix()
    cuda = matlab_root / 'sys/cuda/win64/cuda'
    build_dir = out / 'build'
    commands = {
        'configure': [
            'cmake', '-S', str(Path(__file__).resolve().parent), '-B', str(build_dir),
            '-G', 'Ninja', '-DCMAKE_BUILD_TYPE=Release',
            f'-DMatlab_ROOT_DIR={matlab_root.as_posix()}',
            f'-DCMAKE_CXX_COMPILER={host_compiler}',
            f'-DCMAKE_CUDA_HOST_COMPILER={host_compiler}',
            f'-DCMAKE_CUDA_COMPILER={(cuda / "bin/nvcc.exe").as_posix()}',
            f'-DCUDAToolkit_ROOT={cuda.as_posix()}', f'-DRADIA_OUTPUT={out.as_posix()}',
        ],
        'build': ['cmake', '--build', str(build_dir)],
    }
    for name, command in commands.items():
        with (out / f'{name}.log').open('wb') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    receipt = {'binary_sha256': hashlib.sha256((out / 'radia_cuda_ic.mexw64').read_bytes()).hexdigest(),
               'source_sha256': hashlib.sha256(SOURCE.read_bytes()).hexdigest()}
    (out / 'build.json').write_text(json.dumps(receipt, indent=2) + '\n')
    return receipt


def check(engine, binary_dir, out):
    """Run the lifecycle regression on a prebuilt gateway of this exact source; never compiles."""
    binary_dir, out = Path(binary_dir).resolve(), Path(out).resolve()
    receipt = json.loads((binary_dir / 'build.json').read_text())
    binary = binary_dir / 'radia_cuda_ic.mexw64'
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != receipt['source_sha256']:
        raise RuntimeError('Prebuilt IC lifecycle gateway was compiled from a different source')
    if hashlib.sha256(binary.read_bytes()).hexdigest() != receipt['binary_sha256']:
        raise RuntimeError('Prebuilt IC lifecycle gateway does not match its build receipt')
    out.mkdir(parents=True, exist_ok=False)
    engine.addpath(str(Path(__file__).parent), nargout=0)
    engine.addpath(str(binary_dir), '-begin', nargout=0)
    result = dict(engine.validate_ic_lifecycle(True, nargout=1))
    result.update(receipt)
    result['limitation'] = 'Simulates selected-device mismatch; physical multi-GPU switching remains unverified'
    (out / 'result.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--build-only', action='store_true', help='compile the test gateway into --out')
    mode.add_argument('--binary-dir', type=Path, help='run on a prebuilt gateway')
    parser.add_argument('--matlab-root', type=Path)
    parser.add_argument('--host-compiler', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.build_only:
        if args.matlab_root is None or args.host_compiler is None:
            parser.error('--build-only requires --matlab-root and --host-compiler')
        result = build(args.out, args.matlab_root, args.host_compiler)
    else:
        import matlab.engine

        engine = matlab.engine.start_matlab('-nodesktop -nosplash -singleCompThread')
        try:
            result = check(engine, args.binary_dir, args.out)
        finally:
            engine.quit()
    print(json.dumps(result, indent=2))
