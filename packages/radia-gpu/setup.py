"""Mark the externally built extension wheel as platform and Python ABI specific."""

from pathlib import Path

from setuptools import Distribution, setup


class NativeDistribution(Distribution):
    def has_ext_modules(self):
        return True


package = Path(__file__).resolve().parent / "src/radia_gpu"
if not any(path.suffix in {".so", ".pyd"} for path in package.iterdir()):
    raise RuntimeError("Stage the verified CUDA extensions before building a companion wheel")

setup(distclass=NativeDistribution)
