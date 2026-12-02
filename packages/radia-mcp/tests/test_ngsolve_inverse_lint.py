"""Guards: the public Python lint tools report unsafe inverse selections."""

from radia_mcp.radia_ngsolve.server import get_radia_lint_rules, lint_radia_script


def test_inverse_selection_findings(tmp_path, monkeypatch):
    monkeypatch.setenv("RADIA_MCP_LINT_ROOTS", str(tmp_path))
    script = tmp_path / "solve.py"
    script.write_text(
        'a.mat.Inverse(fes.FreeDofs(coupling=True))\n'
        'b.mat.Inverse(\n'
        '    fes.FreeDofs(), inverse="PARDISO",\n'
        ')\n'
        'c.mat.Inverse(freedofs, "pardiso")\n'
        'd.mat.Inverse(freedofs=freedofs, inverse=None)\n',
        encoding="utf-8",
    )
    result = lint_radia_script(str(script))
    assert "L   1 [HIGH] inverse-without-explicit-solver" in result
    assert "L   2 [ERROR] pardiso-requested" in result
    assert "L   5 [ERROR] pardiso-requested" in result
    assert "L   6 [HIGH] inverse-without-explicit-solver" in result
    assert 'inverse="sparsecholesky"' in result
    rules = get_radia_lint_rules()
    assert "inverse-without-explicit-solver" in rules
    assert "pardiso-requested" in rules


def test_explicit_inverse_and_wrapper_are_clean(tmp_path, monkeypatch):
    monkeypatch.setenv("RADIA_MCP_LINT_ROOTS", str(tmp_path))
    script = tmp_path / "solve.py"
    script.write_text(
        'a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky")\n'
        'CheckedInverse(a.mat, fes.FreeDofs(), "symmetric system")\n'
        '# a.mat.Inverse()\n',
        encoding="utf-8",
    )
    assert lint_radia_script(str(script)).startswith("[OK]")
