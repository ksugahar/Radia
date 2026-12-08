# Release wheel validation

Run Radia Native Release on GitHub-hosted `windows-2022` at the fixed
candidate SHA. The workflow builds, installs and tests the CPU wheel using
Python 3.12, MSVC 14.44 and pip MKL. Use the exact wheel and its SHA-256 for
every adopted validation case. Failed or incomplete adopted validation
blocks publication.

Use `release-quad` to verify the CPU receipt, native CI identity and
validated artifact hashes at that SHA. Deployment consumes the exact verified
wheel. Linux wheels remain lab-internal.

A passing same-SHA Linux GB200 receipt, including CPU/GPU parity evidence,
qualifies the GPU route for release notes. Without that receipt, mark the
route experimental. Simulink publication is paused pending CPU MEX
qualification in its own phase.

## Exact-wheel deployment

Editable development installs are confined to the build host. Runtime
maintenance uses a verified wheel and the private settings
`RADIA_RELEASE_SSH_VALIDATION`, `RADIA_RELEASE_HOSTNAME_VALIDATION` and
`RADIA_RELEASE_PYTHON_VALIDATION` for the configured SSH alias, expected
hostname and absolute Python path.

`python tools/release_quad.py phase8 --source-sha SHA --manifest FILE`
verifies the release tag commit, checks the CPU wheel hash before and after
staging, and installs the exact pinned fork wheels from
`tools/ci_fork_wheels.json` together with Radia. A fresh interpreter checks
the import origin, installed RECORD against the candidate wheel, fork SDK
identity and `pip check`. The controller removes its staged files and
verifies cleanup. `phase9` checks the installed version, import and ABI
without installing packages.

## Licensed Cubit converter input

On the licensed Windows build host, run this command with Python 3.12 from a
clean checkout at the candidate SHA.

```powershell
python tools/cubit_converter_release.py build <candidate-sha> <new-build-directory>
```

The command builds only the converter, runs CTest and the headless Cubit
cylinder check, and writes the extension and its manifest to the
`handoff` subdirectory. The manifest binds the candidate SHA, Cubit SDK
version and hashes of the binary and test result.

For a release, make the manifest and extension available as sibling files
at the approved HTTPS artifact location. Provide the manifest URL through
`RADIA_CUBIT_MANIFEST_URL` and the manifest SHA-256 through
`RADIA_CUBIT_MANIFEST_SHA256`. The hosted Windows tag job verifies both
hashes and the source SHA before staging the extension. The manual CPU
check produces a separate, non-release wheel.
