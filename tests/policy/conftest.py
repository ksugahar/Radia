"""Shared discovery for policy tests against the unchanged checkout."""

import pytest


@pytest.fixture(scope="module")
def _checkout_inputs(request):
    # Keep the production module's cached frozenset. python_inputs returns
    # a fresh set on every call, and event decisions still run in full.
    return request.module.impact._ams_inputs()


@pytest.fixture
def checkout_inputs(request, monkeypatch, _checkout_inputs):
    monkeypatch.setattr(request.module.impact, "_ams_inputs", lambda: _checkout_inputs)
