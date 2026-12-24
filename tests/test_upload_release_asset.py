from __future__ import annotations

import importlib.util
from pathlib import Path
import sys
import urllib.error

import pytest


_SCRIPT = Path(__file__).resolve().parents[1] / "tools" / "upload_release_asset.py"
if str(_SCRIPT.parent) not in sys.path:
    sys.path.insert(0, str(_SCRIPT.parent))
_SPEC = importlib.util.spec_from_file_location("upload_release_asset", _SCRIPT)
assert _SPEC is not None and _SPEC.loader is not None
upload_release_asset = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(upload_release_asset)


def _http_error(code: int) -> urllib.error.HTTPError:
    return urllib.error.HTTPError(
        "https://api.github.com/test", code, "temporary", {}, None
    )


def test_urlopen_retries_transient_http_error(monkeypatch):
    response = object()
    outcomes = [_http_error(503), _http_error(502), response]
    sleeps = []

    def fake_urlopen(_req, *, timeout):
        assert timeout == 30
        outcome = outcomes.pop(0)
        if isinstance(outcome, Exception):
            raise outcome
        return outcome

    monkeypatch.setattr(upload_release_asset.urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(upload_release_asset.time, "sleep", sleeps.append)

    assert upload_release_asset._urlopen_with_retry(object(), timeout=30) is response
    assert sleeps == [5, 10]


def test_urlopen_does_not_retry_nontransient_http_error(monkeypatch):
    calls = 0

    def fake_urlopen(_req, *, timeout):
        nonlocal calls
        calls += 1
        raise _http_error(404)

    monkeypatch.setattr(upload_release_asset.urllib.request, "urlopen", fake_urlopen)
    monkeypatch.setattr(
        upload_release_asset.time,
        "sleep",
        lambda _delay: pytest.fail("404 must not be retried"),
    )

    with pytest.raises(urllib.error.HTTPError) as exc_info:
        upload_release_asset._urlopen_with_retry(object(), timeout=30)
    assert exc_info.value.code == 404
    assert calls == 1


def test_changelog_section_must_exist_once_with_text():
    """Guards: a release page with the wrong or no text. Assumes: "## <version>" headings."""
    text = "# Changelog\n\n## 2.0.0 - 2026-01-02\n\n- New.\n\n### Fixes\n- A.\n\n## 1.0.0\n\n## 0.9.0\n- Old.\n"
    section = upload_release_asset.changelog_section
    assert section(text, "2.0.0") == "- New.\n\n### Fixes\n- A."
    for version in ("1.0.0", "3.0.0", "0.9"):
        with pytest.raises(ValueError, match="CHANGELOG"):
            section(text, version)


@pytest.mark.parametrize("missing", ("token", "release", "file"))
def test_incomplete_upload_is_an_error(monkeypatch, tmp_path, missing):
    """Guards: a publishing job that turns green without uploading. Assumes: no network."""
    wheel = tmp_path / "a.whl"
    if missing != "file":
        wheel.write_bytes(b"x")
    monkeypatch.setattr(upload_release_asset, "github_token", lambda: "" if missing == "token" else "t")
    monkeypatch.setattr(upload_release_asset, "fetch_release",
                        lambda *_: None if missing == "release" else {"assets": []})
    monkeypatch.setattr(upload_release_asset, "upload_asset", lambda *_: None)
    monkeypatch.setattr(sys, "argv", ["upload", "--repo", "o/r", "--tag", "v1", str(wheel)])
    assert upload_release_asset.main() == 1


def test_created_release_needs_title_and_text(monkeypatch, tmp_path):
    """Guards: a release published with placeholder text. Assumes: argparse exits with 2."""
    monkeypatch.setattr(sys, "argv", ["upload", "--repo", "o/r", "--tag", "v1", "--create-if-missing",
                                      "--title", "Radia 1", str(tmp_path / "a.whl")])
    with pytest.raises(SystemExit) as stopped:
        upload_release_asset.main()
    assert stopped.value.code == 2
