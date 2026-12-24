"""Add the verified CUDA payload to a Windows Radia wheel."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
from tempfile import TemporaryDirectory

from python_gpu_payload import stage
from verify_cpu_wheel import verify


def assemble(wheel, native, source):
    if not wheel.name.endswith("-win_amd64.whl"):
        raise ValueError("CUDA bundling requires a win_amd64 wheel")
    verify(wheel, cuda_free=True)
    with TemporaryDirectory(dir=wheel.parent) as scratch:
        root = Path(scratch)
        subprocess.run([sys.executable, "-m", "wheel", "unpack", str(wheel),
                        "--dest", str(root)], check=True)
        unpacked, = root.iterdir()
        package = unpacked / "radia" / "_gpu"
        package.mkdir()
        adapters = Path(__file__).resolve().parents[1] / "packages/radia-gpu/src/radia_gpu"
        for path in sorted(adapters.glob("*.py")):
            shutil.copyfile(path, package / path.name)
        stage(native, package, source, sysconfig.get_config_var("EXT_SUFFIX"))
        subprocess.run([sys.executable, "-m", "wheel", "pack", str(unpacked),
                        "--dest-dir", str(root)], check=True)
        result = root / wheel.name
        size = result.stat().st_size
        print(f"Windows Radia wheel: {size / 1_000_000:.2f} MB")
        if size > 100_000_000:
            raise ValueError(f"Windows Radia wheel exceeds 100 MB: {size} bytes")
        verify(result, bundled_gpu=True, source_sha=source)
        os.replace(result, wheel)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("source")
    args = parser.parse_args()
    assemble(args.wheel, args.native, args.source)
