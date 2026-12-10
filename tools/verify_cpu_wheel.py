"""Reject GPU/product integration payloads in the independently released CPU wheel."""
from __future__ import annotations

import argparse
from email.parser import Parser
import json
from pathlib import Path, PurePosixPath
import re
import zipfile


# Retired circuit-simulator integration packages, under their original
# names (a short vendor prefix before "spice") and the neutral name spicesim
# they carry in the published history. The CPU package has no such module.
CIRCUIT_SIMULATOR_PACKAGE = re.compile(r'(?:py)?[a-z]{0,3}spice(?:sim)?')


def verify(path: Path) -> dict:
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        if len(names) != len(set(names)):
            raise ValueError("Duplicate wheel archive member")
        metadata_paths = [name for name in names if name.endswith('.dist-info/METADATA')]
        if len(metadata_paths) != 1:
            raise ValueError('Expected exactly one CPU distribution metadata record')
        metadata = Parser().parsestr(archive.read(metadata_paths[0]).decode('utf-8'))
        if metadata['Name'] != 'radia':
            raise ValueError('CPU wheel must be the radia distribution')
        forbidden = []
        retired_equation = []
        gpu_payloads = []
        for name in names:
            member = PurePosixPath(name.lower())
            if member.parent == PurePosixPath('radia') and re.match(r'^_(gpu_|hdiv_cuda|fem_cuda|peec_(?:fin|hacapk|bem)_cuda)', member.name):
                gpu_payloads.append(name)
            if (member.parts[:2] == ('radia', 'equation')
                    or (member.parent == PurePosixPath('radia')
                        and member.name.startswith('_equation')
                        and member.suffix in {'.pyd', '.so', '.dylib'})):
                retired_equation.append(name)
            if (set(member.parts) & {'matlab', 'simulink', 'radia_simulink'}
                    or member.stem in {'matlab', 'simulink', 'radia_simulink'}
                    or any(CIRCUIT_SIMULATOR_PACKAGE.fullmatch(part)
                           for part in (*member.parent.parts, member.stem))
                    or member.suffix in {'.m', '.mlx', '.slx', '.mdl', '.mexw64',
                                         '.mexa64', '.mexmaci64', '.mexmaca64', '.cu', '.cuh'}
                    or any(suffix.startswith('.mex') for suffix in member.suffixes)
                    or member.name in {'matlab_bridge.py', 'vim_matlab_bridge.py',
                                       'application_interface_manifest.json'}):
                forbidden.append(name)
        for requirement in metadata.get_all('Requires-Dist', []):
            dependency = re.split(r'[\s\[<>=!~;(]', requirement, maxsplit=1)[0]
            dependency = re.sub(r'[-_.]+', '-', dependency).lower()
            if dependency in {'radia-simulink', 'matlab', 'matlabengine', 'matlab-engine-for-python'}:
                forbidden.append('Requires-Dist: ' + requirement)
        if gpu_payloads:
            raise ValueError('CPU wheel contains GPU payload: ' + ', '.join(gpu_payloads))
        if retired_equation:
            raise ValueError('CPU wheel contains retired equation payload: ' + ', '.join(retired_equation))
        if forbidden:
            raise ValueError('CPU wheel contains radia-simulink integration payload: ' + ', '.join(forbidden))
    return dict(passed=True, distribution='radia', version=metadata['Version'],
                gpu_integration_absent=True, runtime_qualified=False,
                retired_equation_absent=True, files=len(names))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('wheel', type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.wheel), indent=2))
