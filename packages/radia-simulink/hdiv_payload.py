"""Stage explicitly selected, exact-commit bounded HDiv CUDA artifacts."""
from pathlib import Path
import hashlib
import json
import shutil

DEVICE_WRAPPERS = ('solveHDivElements.m', 'solveNonlinearHDivElements.m', 'PreparedHDivNonlinear.m',
                   'HDivBHMaterial.m', 'makeHDivBHMaterial.m', 'HDivDeviceMass.m', 'HDivDeviceOperator.m',
                   'prepareHDivDeviceSetup.m', 'loadHDivDeviceSetup.m', 'readHDivDeviceSetup.m',
                   'AnalyticChargeGram.m')
DEVICE_INTERNALS = ('runPythonProcess.m', 'pythonProcessPath.m')
DEVICE_BINARY = 'radia_hdiv_device.mexw64'
PROJECTION_BINARY = 'radia_cuda_projection.mexw64'


SIMULINK_WRAPPERS = ('matlab/radia_hdiv_gpu_sfun.m',
    'matlab/+radia/+simulink/hdivGPUWorkflowSFunction.m',
    'matlab/+radia/+simulink/validateHDivGPUWorkflowConfig.m',
    'matlab/+radia/+simulink/HDivGPUWorkflow.md',
    'matlab/radia_hdiv_gpu_workflow.slx')

DOCUMENTATION_FILES = ('THIRD_PARTY_NOTICES.md', 'licenses/PYBIND11-LICENSE.txt',
                       'licenses/NGSOLVE-LICENSE.txt', 'licenses/NETGEN-LICENSE.txt',
                       'docs/python-gpu-runtime.md')


def stage_documentation(source, package):
    source, package = Path(source), Path(package)
    for name in DOCUMENTATION_FILES:
        target = package / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source / name, target)
    return set(DOCUMENTATION_FILES)


def wheel_tag(python_selected, platform, version):
    if python_selected:
        if platform != 'win32':
            raise RuntimeError('Windows native binding wheel required')
        tag = f'cp{version[0]}{version[1]}'
        return tag, tag, 'win_amd64'
    return 'py3', 'none', 'win_amd64'


def runtime_contract(python_selected):
    interfaces = {
        'matlab_gpu': ['MATLAB R2026a', 'Parallel Computing Toolbox', 'NVIDIA GPU/driver'],
        'simulink_gpu': ['MATLAB R2026a', 'Parallel Computing Toolbox', 'Simulink', 'NVIDIA GPU/driver'],
        'python_cpu': ['Compatible Python, NumPy and NGSolve'],
        'spicesim': ['User-installed SpiceSim'],
    }
    if python_selected:
        interfaces['python_gpu'] = ['Qualified CPython/NGSolve ABI', 'NVIDIA GPU/driver',
                                    'Qualified NVIDIA CUDA runtime packages']
    return ['Windows x64'], interfaces


def stage_fmm(root, package, commit, folder):
    root, package, folder = Path(root), Path(package), Path(folder)
    receipt = json.loads((folder / 'build.json').read_text(encoding='utf-8'))
    if (not receipt.get('accepted') or receipt.get('source_dirty', True)
            or receipt.get('source_commit') != commit or receipt.get('taskmanager_used', True)
            or receipt.get('python_adapter_required', True)):
        raise RuntimeError('FMM requires clean exact-commit native provenance')
    for relative, digest in receipt['source_sha256'].items():
        if Path(relative).is_absolute() or '..' in Path(relative).parts:
            raise RuntimeError('Invalid FMM source path')
        if hashlib.sha256((root / relative).read_bytes()).hexdigest() != digest:
            raise RuntimeError('FMM source mismatch: ' + relative)
    binary = folder / 'radia_cuda_fmm.mexw64'
    if hashlib.sha256(binary.read_bytes()).hexdigest() != receipt['binary_sha256']:
        raise RuntimeError('FMM binary mismatch')
    target = package / 'matlab' / binary.name
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(binary, target)
    public = {key: receipt[key] for key in ('schema', 'source_commit', 'source_dirty',
              'source_sha256', 'binary_sha256', 'matlab', 'taskmanager_used', 'python_adapter_required')}
    (package / 'fmm-build.json').write_text(json.dumps(public, indent=2) + '\n')
    return {'matlab/' + binary.name, 'fmm-build.json'}


def stage_device(root, package, commit, folder):
    """Stage the plain MEX linked from the exact-commit nvcc kernel object."""
    root, package, folder = Path(root), Path(package), Path(folder)
    binary = folder / DEVICE_BINARY
    receipt = json.loads(Path(str(binary) + '.build.json').read_text(encoding='utf-8'))
    if (receipt.get('schema') != 'radia.hdiv-mex-build.v1' or receipt.get('source_dirty') is not False
            or receipt.get('source_commit') != commit or receipt.get('mexcuda') is not False):
        raise RuntimeError('HDiv device MEX requires clean exact-commit plain-MEX provenance')
    for relative, digest in receipt['source_sha256'].items():
        if Path(relative).is_absolute() or '..' in Path(relative).parts:
            raise RuntimeError('Invalid HDiv device source path')
        source = root / relative
        if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest() != digest:
            raise RuntimeError('HDiv device source mismatch: ' + relative)
    digest = hashlib.sha256(binary.read_bytes()).hexdigest()
    if digest != receipt['binary_sha256']:
        raise RuntimeError('HDiv device binary mismatch')
    target = package / 'matlab' / DEVICE_BINARY
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(binary, target)
    expected = {'matlab/' + DEVICE_BINARY, 'hdiv-device-build.json'}
    for name in DEVICE_WRAPPERS:
        relative = Path('matlab/+radia/+gpu') / name
        wrapper = package / relative
        wrapper.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / 'packages/radia-simulink' / relative, wrapper)
        expected.add(relative.as_posix())
    for name in DEVICE_INTERNALS:
        relative = Path('matlab/+radia/+internal') / name
        wrapper = package / relative
        wrapper.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / 'packages/radia-simulink' / relative, wrapper)
        expected.add(relative.as_posix())
    for relative in SIMULINK_WRAPPERS:
        wrapper = package / relative
        wrapper.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / 'packages/radia-simulink' / relative, wrapper)
        expected.add(relative)
    public = {key: receipt[key] for key in ('schema', 'source_commit', 'source_dirty', 'source_sha256',
              'binary_sha256', 'cuda_object', 'mexcuda')}
    (package / 'hdiv-device-build.json').write_text(json.dumps(public, indent=2) + '\n')
    return expected


def stage_projection(root, package, commit, folder):
    """Stage the standalone field projection MEX; no shipped wrapper calls it."""
    root, package, folder = Path(root), Path(package), Path(folder)
    receipt = json.loads((folder / 'build.json').read_text(encoding='utf-8'))
    if receipt.get('fault_injection') is not False or receipt.get('lifecycle_diagnostic') is not False:
        raise RuntimeError('Diagnostic or unknown projection build cannot be staged for release')
    if (not receipt.get('accepted') or receipt.get('source_dirty', True)
            or receipt.get('source_commit') != commit or receipt.get('taskmanager_started', True)):
        raise RuntimeError('Projection requires clean exact-commit native provenance')
    for relative, digest in receipt['source_sha256'].items():
        if Path(relative).is_absolute() or '..' in Path(relative).parts:
            raise RuntimeError('Invalid projection source path')
        source = root / relative
        if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest() != digest:
            raise RuntimeError('Projection source mismatch: ' + relative)
    binary = folder / PROJECTION_BINARY
    digest = hashlib.sha256(binary.read_bytes()).hexdigest()
    if digest != receipt['binary_sha256']:
        raise RuntimeError('Projection binary mismatch')
    target = package / 'matlab' / PROJECTION_BINARY
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(binary, target)
    public = dict(source_commit=commit, source_dirty=False, binary_sha256=digest, source_sha256=receipt['source_sha256'],
                  matlab=receipt['matlab'], taskmanager_started=False, fault_injection=False, lifecycle_diagnostic=False)
    (package / 'projection-build.json').write_text(json.dumps(public, indent=2) + '\n')
    return {'matlab/' + PROJECTION_BINARY, 'projection-build.json'}
