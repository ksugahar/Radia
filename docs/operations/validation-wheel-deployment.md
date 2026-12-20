# Release wheel validation

Run Radia Native Release on GitHub-hosted `windows-2022` at the fixed
candidate SHA. The workflow builds, installs and tests the CPU wheel using
Python 3.12, MSVC 14.44 and pip MKL. Use the exact wheel and its SHA-256 for
every adopted validation case. Failed or incomplete adopted validation
blocks publication.

Use `release-quad` to verify the CPU receipt, native CI identity and
validated artifact hashes at that SHA. Deployment consumes the exact verified
wheel. Linux wheels remain lab-internal.

The Windows GPU wheel requires passing CPU/GPU agreement at its own SHA
on the build host workstation GPU. After access approval, Wisteria-A measurements can support
CPU-relative GPU speed claims. Simulink publication is paused pending CPU MEX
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

## Cubit evaluator

The hosted Windows build compiles the evaluator using headers and import
libraries extracted from the hash-pinned public Coreform Cubit installer.
The Radia wheel includes the evaluator extension. Cubit and its license
are supplied by the runtime host. Run licensed headless converter checks
on the Windows build host before pushing converter changes.
