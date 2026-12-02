"""Load the IH producer from a checkout path for its fixture clients."""
import importlib.util
from pathlib import Path
import sys


def load():
    name = "radia_simulink_ih_operator_oracle"
    if name in sys.modules:
        return sys.modules[name]
    path = Path(__file__).with_name("ih_operator_assembly.py")
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load IH operator producer at {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
    except BaseException:
        sys.modules.pop(name, None)
        raise
    return module
