"""Privacy source bindings reject numerical and literal changes."""
import importlib.util
from pathlib import Path

spec = importlib.util.spec_from_file_location("privacy_source_contract", Path(__file__).resolve().parents[1] / "validation_test/radia_mcp/privacy_source_contract.py")
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)

def test_cpp_redaction_preserves_literals_and_directives():
    original = '#define K 2\nconst char *s="//literal"; auto x=R"tag(/*literal*/)tag"; double y=1.0; // private runtime\n'
    redacted = original.replace('private runtime', 'execution runtime')
    assert c.cpp_tokens(original) == c.cpp_tokens(redacted)
    assert c.cpp_tokens(original) != c.cpp_tokens(original.replace('1.0', '1.1'))
    assert c.cpp_tokens(original) != c.cpp_tokens(original.replace('//literal', '//changed'))
    assert c.cpp_tokens('#define K 2\nK') != c.cpp_tokens('#define K 2 K')
    assert c.cpp_tokens('x + + y') != c.cpp_tokens('x ++ y')

def test_updated_byte_hash_cannot_authorize_numerical_drift():
    path = 'src/core/rad_hacapk_hdiv.cpp'
    historical = 'double value=1.0; // original comment\n'
    redacted = 'double value=1.0; // neutral comment\n'
    record = {'method': c.AUDITED_PATHS[path], 'historical_text_sha256': c.text_sha256(historical), 'published_text_sha256': c.text_sha256(redacted), 'semantic_sha256': c.semantic_sha256(path, historical)}
    assert c.verifies_redaction(path, c.text_sha256(historical), redacted, record)
    drift = redacted.replace('1.0', '1.1')
    record['published_text_sha256'] = c.text_sha256(drift)
    assert not c.verifies_redaction(path, c.text_sha256(historical), drift, record)
    assert not c.verifies_redaction('unknown.cpp', c.text_sha256(historical), drift, record)

def test_matlab_exact_runtime_pair_only():
    path = 'validation_test/radia_mcp/generate_motor_angle_family_mex_artifact.m'
    old = 'metadata = struct("hostname", hostName); power = 2;\n'
    new = 'metadata = struct("platform_class", string(computer(\'arch\'))); power = 2;\n'
    assert c.semantic_sha256(path, old) == c.semantic_sha256(path, new)
    assert c.semantic_sha256(path, old) != c.semantic_sha256(path, new.replace('power = 2', 'power = 3'))


def test_python_runtime_pair_rejects_physics_code_drift():
    path = "validation_test/maglev/ecb_foster_lorentz_3d_reference.py"
    old = 'runtime = {"host": socket.gethostname()}; power = 1.0'
    new = 'runtime = {"platform_class": platform.system()}; power = 1.0'
    assert c.semantic_sha256(path, old) == c.semantic_sha256(path, new)
    assert c.semantic_sha256(path, old) != c.semantic_sha256(path, new.replace('power = 1.0', 'power = 1.1'))


def test_module_docstring_and_json_redactions_reject_physics_changes():
    path = "docs/maglev/demos/team28/team28_axisym_fem.py"
    old = '"""Old provenance"""\npower = 1.0\n'
    new = '"""Neutral provenance"""\npower = 1.0\n'
    assert c.semantic_sha256(path, old) == c.semantic_sha256(path, new)
    assert c.semantic_sha256(path, old) != c.semantic_sha256(path, new.replace('1.0', '1.1'))
    path = "validation_test/maglev/team28_axisym_fem_height_sweep.json"
    old = '{"host":"worker-one","power":1.0}'
    new = '{"power":1.0,"source_privacy_redactions":{}}'
    assert c.semantic_sha256(path, old) == c.semantic_sha256(path, new)
    assert c.semantic_sha256(path, old) != c.semantic_sha256(path, new.replace('1.0', '1.1'))
