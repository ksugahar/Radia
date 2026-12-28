"""Bounded local push checks. Never imports numerical packages or runs native jobs."""
from __future__ import annotations
import ast
import importlib.util
import json
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile
import time

try:
    from push_process_tree import run_process_tree
except ModuleNotFoundError as exc:
    if exc.name != "push_process_tree":
        raise
    from tools.push_process_tree import run_process_tree

# Per-command budgets in seconds.  The shared precheck measured 255.76 s for the
# policy tests alone, so the former fixed 180 s limit failed healthy pushes.
# With every CPU busy, passing checks of a CI change took 1500 s together.
COMMAND_BUDGETS_S = {'policy_lint': 900, 'compact_tests': 3600}
POLICY_LINT_NAMES = {'policy_lint', 'policy lint'}

COMPACT_TESTS = ['tests/policy', 'tests/test_ci_execution_policy.py', 'tests/test_ams_ci_contract.py']
SIMULINK_COMPACT = ('tests/test_simulink_release_package.py',
                    'tests/test_matlab_python_parity_manifest.py')
GPU_COMPACT = ('tests/test_cpu_gpu_formula_sources.py', 'tests/test_python_gpu_distribution.py', 'tests/test_radia_gpu_contract.py',
               'tests/test_hdiv_gpu_build_contract.py')
MCP_PREFIX = 'packages/radia-mcp/'
HEAVY_PROFILES = ('solver-numerics', 'solver-heavy', 'native-smoke', 'native-field', 'ams')
POLICY_INPUTS = {'tools/policy_lint.py', 'tools/check_public_names.py'}
NATIVE_TEST_IMPORTS = {'radia', 'ngsolve', 'netgen', 'cubit', '_radia_pybind'}
# This harness runs real native collection in a child pytest process.
NATIVE_SUBPROCESS_TESTS = {'tests/test_partial_collection_is_refused.py'}

def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def positive_literal_conflicts(text, pattern, edited_lines=None):
    """Only positive membership assertions: negative/synthetic fixtures aren't demands."""
    tree = ast.parse(text)
    result = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert) and isinstance(node.test, ast.Compare):
            test = node.test
            if len(test.ops) == 1 and isinstance(test.ops[0], ast.In):
                value = test.left
                if isinstance(value, ast.Constant) and isinstance(value.value, str) and pattern.search(value.value):
                    if edited_lines is None or edited_lines.intersection(range(node.lineno, node.end_lineno + 1)):
                        result.append(node.lineno)
    return result

def minimal_import_findings(text, edited_lines=None):
    """Conservative all-scope direct imports, not a claim of transitive proof.

    When edited_lines is given, statically named imports count only if they touch an
    edited line, like positive_literal_conflicts.  Unresolved dynamic imports stay
    file-wide: an edit elsewhere can change the name they import.
    """
    tree = ast.parse(text)
    findings = []
    for node in ast.walk(tree):
        if edited_lines is not None and isinstance(node, (ast.Import, ast.ImportFrom, ast.Call)) and not edited_lines.intersection(range(node.lineno, node.end_lineno + 1)):
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                continue
            if isinstance(node, ast.Call) and node.args and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                continue
        modules = []
        if isinstance(node, ast.Import): modules = [a.name for a in node.names]
        if isinstance(node, ast.ImportFrom): modules = [node.module or '']
        if any(m.split('.')[0] == 'radia' for m in modules):
            findings.append({'line': node.lineno, 'reason': 'CPU radia dependency in minimal MCP test'})
        if isinstance(node, ast.Call) and (isinstance(node.func, ast.Name) and node.func.id == '__import__' or isinstance(node.func, ast.Attribute) and node.func.attr == 'import_module'):
            if not node.args or not isinstance(node.args[0], ast.Constant) or not isinstance(node.args[0].value, str):
                findings.append({'line': node.lineno, 'reason': 'unresolved dynamic import requires lane review'})
            elif node.args[0].value.split('.')[0] == 'radia':
                findings.append({'line': node.lineno, 'reason': 'dynamic CPU radia dependency in minimal MCP test'})
    return findings

def git(root, *args):
    return subprocess.check_output(['git', '-c', f'safe.directory={root}', *args], cwd=root, text=True, encoding='utf-8').strip()

def renamed_sources(raw):
    """Index destinations from the same rename-aware diff used for routing."""
    fields = iter(raw.rstrip('\0').split('\0')) if raw else iter(())
    sources = {}
    for status in fields:
        source = next(fields)
        if status.startswith(('R', 'C')):
            destination = next(fields)
            if status.startswith('R'):
                sources[destination] = source
    return sources


def changed_lines(root, base, candidate, path, previous_path=None):
    """Do not promote historical assertions elsewhere in an edited file to new debt."""
    if previous_path is None:
        diff = git(root, 'diff', '--unified=0', base, candidate, '--', f':(literal){path}')
    else:
        diff = git(root, 'diff', '--unified=0', f'{base}:{previous_path}', f'{candidate}:{path}')
    lines = set()
    for start, count in re.findall(r'^@@ -\d+(?:,\d+)? \+(\d+)(?:,(\d+))? @@', diff, re.M):
        lines.update(range(int(start), int(start) + (int(count) if count else 1)))
    return lines


def documentation(path):
    return (
        path.endswith(('.md', '.rst', '.ipynb'))
        or (path.startswith(('.agents/skills/', 'docs/', MCP_PREFIX + 'docs/'))
            and not path.endswith(('.py', '.ps1', '.sh', '.js', '.m')))
        or (path.startswith(MCP_PREFIX + 'src/') and '/knowledge/' in path)
    )

def collection_imports(path):
    """Yield unconditional imports executed when a test module is loaded."""
    for node in ast.parse(path.read_text(encoding='utf-8-sig')).body:
        if isinstance(node, ast.Import):
            yield from (alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0:
            yield node.module or ''
        else:
            value = node.value if isinstance(node, (ast.Assign, ast.Expr)) else None
            if not (isinstance(value, ast.Call)
                    and isinstance(value.func, ast.Attribute)
                    and isinstance(value.func.value, ast.Name)
                    and value.func.value.id == 'pytest'
                    and value.func.attr == 'importorskip'
                    and value.args and isinstance(value.args[0], ast.Constant)
                    and isinstance(value.args[0].value, str)):
                continue
            yield value.args[0].value


def imports_native_at_collection(root, path):
    """Follow test helpers imported at collection, without executing them."""
    pending = [path]
    seen = {path}
    while pending:
        for module in collection_imports(pending.pop()):
            package = module.split('.', 1)[0]
            if package in NATIVE_TEST_IMPORTS:
                return True
            if package in {'tests', 'validation_test'}:
                helper = root.joinpath(*module.split('.')).with_suffix('.py')
                if helper.is_file() and helper not in seen:
                    seen.add(helper)
                    pending.append(helper)
    return False


def select_tests(root, paths, tier, data, ownership, mcp, symbols, previous=None):
    """Compose the existing tier and MCP selectors with lane-local fallbacks."""
    rules = data['impact_rules']
    heavy = NATIVE_SUBPROCESS_TESTS.union(*(tier.profile_paths(data, name) for name in HEAVY_PROFILES))
    light = set().union(*(tier.profile_paths(data, name) for name in
                         ('fast-contracts', 'repo-contracts', 'native-build-contracts')))
    routing = json.loads((root / 'tools/ci_runner_routing.json').read_text(encoding='utf-8'))
    for declaration in routing['light'].values():
        light.update(declaration['entrypoints'])
    heavy -= light
    mcp_validations = {
        path for path in tier.profile_paths(data, 'mcp')
        if path.startswith('validation_test/radia_mcp/')
    }
    heavy.update(mcp_validations)
    selected = set(tier.select_impact_tests(
        [], paths, previous_manifest=previous, manifest=data
    )) - heavy
    # Explicit light declarations remain enforceable by the source-only guard.
    # Unclassified tests with unconditional native imports need a native lane.
    heavy.update(
        path for path in (selected | set(paths)) - light - heavy
        if path.startswith(('tests/', 'packages/radia-simulink/tests/'))
        and Path(path).name.startswith('test_') and path.endswith('.py')
        and (root / path).is_file() and imports_native_at_collection(root, root / path)
    )
    selected -= heavy
    package_tests = set()
    unmapped = {}
    for path in paths:
        owners = ownership(path)['owners']
        docs = documentation(path)
        mapped = any(set(tests) - heavy and tier.impact_rule_matches(source, tests, path)
                     for source, tests in rules.items())
        direct_test = (
            path.startswith(('tests/', 'packages/radia-simulink/tests/'))
            and Path(path).name.startswith('test_') and path.endswith('.py')
            and (root / path).is_file()
        )
        if direct_test and path not in heavy:
            selected.add(path)

        mcp_package = path.startswith(MCP_PREFIX) or path == '.github/workflows/radia-mcp-matrix.yml'
        if mcp.needs_inverse_contract(path):
            selected.add(mcp.INVERSE_CONTRACT)
        if mcp_package and not docs:
            package = set(mcp.build_plan(
                [path], changed_symbols_by_file=symbols, include_always=False
            )['package_tests'])
            package_tests.update(package)
            mapped = mapped or bool(package)

        if path == 'tests/test_tier_manifest.json':
            selected.update({'tests/test_run_test_tier.py', 'tests/test_test_tier_policy.py'})
            continue
        if docs or direct_test or mapped or path in mcp_validations:
            continue
        for lane in owners:
            unmapped.setdefault(lane, []).append(path)

    if {'repo', 'radia'} & unmapped.keys():
        selected.update(COMPACT_TESTS)
    if 'radia-simulink' in unmapped:
        selected.update(SIMULINK_COMPACT)
    if 'radia-gpu' in unmapped:
        selected.update(GPU_COMPACT)
    if 'radia-mcp' in unmapped:
        package_tests.update(mcp.ALWAYS_TESTS)

    # Whole-file selectors supersede individual nodes from the same file.
    package_tests = {test for test in package_tests
                     if '::' not in test or test.split('::', 1)[0] not in package_tests}
    return sorted(selected), sorted(package_tests), unmapped


def plan(root, base, candidate):
    if not re.fullmatch(r'[0-9a-f]{40}', candidate):
        raise ValueError('candidate must be a full immutable Git SHA')
    actual = git(root, 'rev-parse', 'HEAD')
    if actual != candidate or git(root, 'status', '--porcelain', '--untracked-files=no'):
        raise ValueError('local push checks require a clean tracked checkout at exact candidate SHA')
    impact = load(root / 'tools/ams_ci_impact.py', 'local_impact')
    try:
        git(root, 'cat-file', '-e', f'{base}^{{commit}}')
        raw = git(root, 'diff', '--name-status', '-z', '-M', base, candidate)
    except subprocess.CalledProcessError as exc:
        raise ValueError(f'cannot compare base {base}; fetch the remote base commit/history and retry') from exc
    paths = sorted(impact.changed_paths(raw)) if raw else []
    previous_paths = renamed_sources(raw)
    data = impact.manifest()
    def blobs(path):
        return git(root, 'show', f'{base}:{path}'), git(root, 'show', f'{candidate}:{path}')
    lanes = {lane: dict(zip(('required', 'reason'), impact.lane_required(lane, paths, blobs, data))) for lane in data['lanes']}
    tier = load(root / 'tools/run_test_tier.py', 'local_tier')
    tier_data = tier.validate_tier_data(root, tier.read_tier_data(tier.MANIFEST))
    mcp = load(root / MCP_PREFIX / 'tools/select_ci_tests.py', 'local_mcp_selector')
    symbols = mcp._changed_symbols_by_file(
        [path for path in paths if not documentation(path)], base, candidate,
    )
    previous = tier.read_previous_manifest(base) if 'tests/test_tier_manifest.json' in paths else None
    local_tests, mcp_tests, unmapped = select_tests(
        root, paths, tier, tier_data,
        lambda path: impact.CONTRACT.owner_rule(data, path), mcp, symbols, previous,
    )
    policy = load(root/'tools/policy_lint.py', 'local_policy')
    findings = []
    for path in paths:
        file = root/path
        if not file.is_file() or not path.endswith('.py'): continue
        text = file.read_text(encoding='utf-8-sig')
        added_lines = changed_lines(root, base, candidate, path, previous_paths.get(path))
        for line in positive_literal_conflicts(text, policy.PUBLIC_RUNTIME_IDENTITY, added_lines):
            findings.append({'path': path, 'line': line, 'reason': 'positive assertion requires policy-banned runtime literal; review required'})
        if path.startswith('packages/radia-mcp/tests/'):
            findings.extend(dict(path=path, **item) for item in minimal_import_findings(text, added_lines))
    return {
        'candidate': candidate, 'base': base, 'changed_paths': paths, 'lanes': lanes,
        'local_tests': local_tests, 'mcp_tests': mcp_tests, 'unmapped_paths': unmapped,
        'static_findings': findings, 'heavy_execution': False,
        'repo_contract_plugin': bool(set(local_tests) & set(tier.profile_paths(tier_data, 'repo-contracts'))),
    }


def mcp_commands(root, base, paths, env):
    """Replay the Python checks from the hosted selftest on the local interpreter."""
    import yaml

    workflow = root / '.github/workflows/radia-mcp-matrix.yml'
    steps = yaml.load(workflow.read_text(encoding='utf-8'), Loader=yaml.BaseLoader)
    steps = steps['jobs']['selftest']['steps']
    selection = root / 'radia-mcp-ci-selection.json'
    command = [sys.executable, MCP_PREFIX + 'tools/select_ci_tests.py',
               '--changed-files-json', '-', '--base', base,
               '--output', str(selection)]
    commands = [
        ('MCP test dependencies',
         [sys.executable, '-c', 'import h5py, mcp, numpy, psutil, pytest, scipy'], root, env, None),
        ('MCP selection', command, root, env, json.dumps(paths)),
    ]
    first_check = False
    for step in steps:
        name = step.get('name', '')
        if name.startswith('Compile check'):
            first_check = True
        if name == 'Upload impact-scoped test plan':
            break
        if not first_check:
            continue
        if name == 'Install Times New Roman for figure-standard renders':
            continue  # The Windows build host supplies the font.
        script = step['run'].strip()
        cwd = root
        if script.startswith('cd packages/radia-mcp\n'):
            cwd = root / MCP_PREFIX
            script = script.split('\n', 1)[1]
        if script.startswith("python - <<'PY'\n") and script.endswith('\nPY'):
            body = script.split('\n', 1)[1].rsplit('\n', 1)[0]
            commands.append((name, [sys.executable, '-c', body], cwd, env, None))
        else:
            for line in script.splitlines():
                if not line.startswith('python '):
                    raise ValueError(f'unsupported MCP selftest command in {name}: {line}')
                commands.append((name, [sys.executable, *line.split()[1:]], cwd, env, None))
    if not any(name == 'Compatibility import check' for name, *_ in commands):
        raise ValueError('MCP compatibility check missing from selftest')
    return commands


def verify_mcp_wheel(root):
    """Build and probe the wheel in a temporary environment with no editable source."""
    env = dict(os.environ)
    env.pop('PYTHONPATH', None)
    with tempfile.TemporaryDirectory(prefix='mcp-wheel-', dir=root.parent) as temporary:
        scratch = Path(temporary)
        subprocess.run([sys.executable, '-m', 'pip', 'wheel', '--no-deps',
                        '--wheel-dir', str(scratch), MCP_PREFIX],
                       cwd=root, env=env, check=True)
        wheel, = scratch.glob('radia_mcp-*.whl')
        subprocess.run([sys.executable, MCP_PREFIX + 'tools/verify_wheel_contents.py', str(wheel)],
                       cwd=root, env=env, check=True)
        runtime = scratch / 'runtime'
        subprocess.run([sys.executable, '-m', 'venv', '--without-pip', str(runtime)],
                       cwd=scratch, env=env, check=True)
        python = runtime / ('Scripts/python.exe' if os.name == 'nt' else 'bin/python')
        subprocess.run([sys.executable, '-m', 'pip', '--python', str(python), 'install',
                        f'{wheel}[maintenance]'], cwd=scratch, env=env, check=True)
        site = subprocess.check_output(
            [str(python), '-I', '-c', 'import sysconfig; print(sysconfig.get_path("purelib"))'],
            cwd=scratch, env=env, text=True,
        ).strip()
        subprocess.run([str(python), '-I', str(root / MCP_PREFIX / 'tools/smoke_mcp_stdio.py'),
                        '--all', '--selftest', '--installed-wheel', '--timeout', '120',
                        '--expect-module-root', site], cwd=scratch, env=env, check=True)


def run(root, base, candidate):
    started = time.monotonic()
    result = plan(root, base, candidate)
    result['planning_seconds'] = round(time.monotonic() - started, 2)
    print(json.dumps(result, ensure_ascii=True), flush=True)
    if result['static_findings']:
        return 1

    for lane, paths in result['unmapped_paths'].items():
        print(f"pre-push: {lane} compact fallback for unmapped paths: {', '.join(paths)}",
              flush=True)
    paths = result['changed_paths']
    lint = [sys.executable, 'tools/policy_lint.py', '--quiet']
    lint_input = None
    # A change to a lint implementation can affect every tracked file.
    if not POLICY_INPUTS.intersection(paths) and len(json.dumps(paths)) < 16000:
        lint.append('--paths-stdin')
        lint_input = json.dumps(paths)
    test_cmd = [sys.executable, '-m', 'pytest', '-q', '-o', 'addopts=', '-p', 'no:cacheprovider']
    tests = result['local_tests']
    env = dict(os.environ, PYTEST_DISABLE_PLUGIN_AUTOLOAD='1', RADIA_SOURCE_ONLY_CONTRACTS='1')
    env['PYTHONPATH'] = os.pathsep.join(
        str(root / path) for path in ('tools', 'packages/radia-simulink/src', MCP_PREFIX + 'src')
    )
    full_policy = any(not documentation(path) or path in {'README.md', 'AGENTS.md', 'CLAUDE.md'}
                      for path in paths)
    if full_policy:
        precheck = load(root / 'tools/ci_precheck.py', 'local_precheck')
        commands = [(name, [sys.executable, *arguments], root, env, None)
                    for name, arguments in precheck.POLICY_COMMANDS + precheck.REPOSITORY_COMMANDS]
        tier = load(root / 'tools/run_test_tier.py', 'local_policy_tier')
        repository_tests, _ = tier.load_profile('repo-contracts')
        tests = [test for test in tests if test not in repository_tests
                 and not test.startswith('tests/policy') and test != 'tests/test_ams_ci_contract.py']
    else:
        commands = [('policy_lint', lint, root, env, lint_input)]
    commands.insert(0, ('commit_messages', [sys.executable, 'tools/check_public_names.py', '--commits',
                                           f'{base}..{candidate}'], root, env, None))
    if tests:
        if result['repo_contract_plugin']:
            tests = ['-p', 'repository_contract_scratch', *tests]
        commands.append(('compact_tests', [*test_cmd, *tests], root, env, None))
    mcp_docs_only = paths and all(path.startswith(MCP_PREFIX + 'docs/')
                                  or path in {MCP_PREFIX + 'README.md', MCP_PREFIX + 'CHANGELOG.md'}
                                  for path in paths)
    if not mcp_docs_only and (result['mcp_tests'] or result['lanes']['radia-mcp-matrix']['required']):
        mcp_env = dict(env, RADIA_MCP_FORCE_MINIMAL='1')
        mcp_env['PYTHONPATH'] = str(root / MCP_PREFIX / 'src')
        commands.extend(mcp_commands(root, base, paths, mcp_env))
        # Tier-manifest mcp tests outside the MCP folders need native radia and
        # NGSolve: run them on the host's installed radia wheel, not source-only.
        native_env = {key: value for key, value in env.items()
                      if key != 'RADIA_SOURCE_ONLY_CONTRACTS'}
        native_env.update(PYTHONPATH=str(root / MCP_PREFIX / 'src'), RADIA_TEST_INSTALLED_WHEEL='1')
        repository_check = (
            "import json, subprocess, sys; "
            "tests = json.load(open('radia-mcp-ci-selection.json', encoding='utf-8'))['repository_tests']; "
            "print('MCP repository tests:', tests or 'none selected', flush=True); "
            "raise SystemExit(subprocess.run([sys.executable, '-m', 'pytest', '-q', '-ra', "
            "'-o', 'addopts=', '-p', 'no:cacheprovider', *tests]).returncode if tests else 0)"
        )
        commands.append(('MCP repository tests', [sys.executable, '-c', repository_check],
                         root, native_env, None))
        wheel_check = 'from local_push_checks import verify_mcp_wheel; from pathlib import Path; verify_mcp_wheel(Path.cwd())'
        commands.append(('MCP installed-wheel checks', [sys.executable, '-c', wheel_check], root, env, None))
    deadline = time.monotonic() + COMMAND_BUDGETS_S['compact_tests']
    for name, command, cwd, environment, input_text in commands:
        print(f'pre-push: running {name}', flush=True)
        budget = (COMMAND_BUDGETS_S['policy_lint'] if name in POLICY_LINT_NAMES
                  else max(0, deadline - time.monotonic()))
        started = time.monotonic()
        try:
            completed = run_process_tree(command, cwd=cwd, env=environment,
                                         input=input_text, encoding='utf-8', timeout=budget)
        except subprocess.TimeoutExpired:
            print(f'local push check {name} exceeded its budget', file=sys.stderr, flush=True)
            return 124
        finally:
            print(f'pre-push: {name} elapsed={time.monotonic() - started:.2f}s', flush=True)
        if name in POLICY_LINT_NAMES:
            deadline = time.monotonic() + COMMAND_BUDGETS_S['compact_tests']
        if completed.returncode:
            return completed.returncode
    if git(root, 'rev-parse', 'HEAD') != candidate or git(root, 'status', '--porcelain', '--untracked-files=no'):
        raise ValueError('candidate checkout changed during local checks')
    return 0
