---
name: deploy
description: Route Radia deployment to its owning release workflow and verify the selected live runtime.
---

# Deploy

For Radia, use `release-quad`: a release follows the release gate in the root
policy (hosted Windows CPU wheel and adopted validation cases at one SHA; a
future Wisteria-A timing run at that SHA after access approval only backs a GPU claim). Deployment targets receive
verified wheels; lab Linux wheels are built from the released tag SHA and stay
in the lab folder. Follow
[verified-wheel deployment](../../../docs/operations/validation-wheel-deployment.md).
Host-specific skill names and runtime mappings are private configuration.

Use `verify-deploy` to confirm fresh imports and exact wheel and native artifact
identity. radia is never an editable install: the build host runs a wheel rebuilt
automatically from `main`, every other runtime receives verified release wheels
only; the one editable install is radia-mcp on the build host. Resolve explicit host/interpreter bindings
before mutation; preserve existing environments, other packages and active jobs.

MCP follows its [independent runtime policy](../../../packages/radia-mcp/docs/operations/mcp-runtime-policy.md).
Cubit has no deployed plugin or menu: the export worker loads the built plugin directory through `CUBIT_PLUGIN_DIR` on its licensed build role only.
Simulink follows `simulink-app-health` and its package-owned release gates.
A Radia release does not install or certify these independent packages.

Use the reviewed owning controller. Do not bypass failed target checks, rebuild
native artifacts on a consumer, or silently substitute a CPU/GPU backend.
