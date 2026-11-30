"""Reject Python runtime routes from MATLAB toolbox payloads."""
from html import unescape
from io import BytesIO
from pathlib import PurePosixPath
import re
from zipfile import ZipFile


PYTHON_MEMBER = re.compile(
    r"\.(?:py|pyc|pyo|pyw|pyd|whl)$|^(?:__pycache__|\+python|"
    r"python(?:w|[0-9.]*)?(?:\.exe|\.dll))$", re.IGNORECASE
)
PYTHON_CALL = re.compile(
    r"\b(?:pyenv|pyrun(?:file)?|pyversion)\b|\bpy\s*\.\s*[a-z_]\w*|"
    r"\bradia\s*\.\s*python\b|\bradia_simulink\s*\.|"
    r"\b(?:radia_application_sfun|prepareHDivDeviceSetup|python_executable)\b|"
    r"\b(?:callPython|runPythonProcess|pythonProcessPath|"
    r"resolveAssemblyPython|selectedPythonExecutable|PythonExecutable)\b|"
    r"\bpython(?:w|[0-9.]*)\.exe\b|\b(?:system|dos|unix)\s*\(\s*['\"]\s*python\b|"
    r"\bpython(?:w|[0-9.]*)?\s+-(?:m|c|I|B)\b|\bRADIA_PYTHON_EXECUTABLE\b",
    re.IGNORECASE,
)


def check_member(name, content):
    path = PurePosixPath(name)
    if any(PYTHON_MEMBER.search(part) for part in path.parts):
        raise ValueError(f"Python runtime member is forbidden: {name}")
    if path.suffix.lower() in {".m", ".xml"}:
        source = content.decode("utf-8-sig")
        if path.suffix.lower() == ".xml":
            source = unescape(source)
        else:
            source = "\n".join(line for line in source.splitlines() if not line.lstrip().startswith("%"))
        if match := PYTHON_CALL.search(source):
            raise ValueError(f"Python runtime route {match.group()} is forbidden: {name}")
    if path.suffix.lower() in {".slx", ".mlx"}:
        with ZipFile(BytesIO(content)) as archive:
            for member in archive.infolist():
                if not member.is_dir():
                    check_member(f"{name}/{member.filename}", archive.read(member))


def check_toolbox(path):
    with ZipFile(path) as archive:
        for member in archive.infolist():
            if not member.is_dir():
                check_member(member.filename, archive.read(member))
