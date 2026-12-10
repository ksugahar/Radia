"""Demand-filled complex impedance grids for temperature-dependent IH."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time

import numpy as np

from radia import esim_cell_problem, esim_depth
from radia.esim_panel_evaluator import _json_value, _solve_cell


def _cache_dir():
    home = Path.home()
    if os.name == "nt":
        root = Path(os.environ.get("LOCALAPPDATA") or home / "AppData" / "Local")
    else:
        root = Path(os.environ.get("XDG_CACHE_HOME") or home / ".cache")
    return root / "radia" / "esim"


def _grid(values, name):
    result = np.array(values, dtype=float, copy=True)
    if (result.ndim != 1 or len(result) < 2 or not np.isfinite(result).all()
            or np.any(np.diff(result) <= 0)):
        raise ValueError(f"{name} must be finite and strictly increasing")
    return result


class LazyESIMTable:
    """Evaluate the same bilinear (T, log H) grid using only visited cells.

    Supply the complete ESIMCellProblemSolver keyword arguments at each
    temperature knot, excluding frequency. Workers each use an independent
    solver, so concurrent cells cannot share mutable depth state.
    """

    def __init__(self, *, temperature_knots, field_knots, cells, frequency,
                 cache_dir=None, workers=1):
        import scipy

        self._t = _grid(temperature_knots, "temperature_knots")
        fields = _grid(field_knots, "field_knots")
        if fields[0] <= 0 or not np.isfinite(frequency) or frequency <= 0:
            raise ValueError("ESIM fields and frequency must be positive")
        self._fields = fields
        self._h = np.log(fields)
        # Copy all inputs before hashing, including any arrays supplied by callers.
        if len(cells) != len(self._t) or any("frequency" in cell for cell in cells):
            raise ValueError("supply one ESIM cell configuration per temperature knot")
        self._cells = deepcopy(cells)
        for cell in self._cells:
            mu = cell.get("complex_mu")
            if isinstance(mu, (list, tuple)) and len(mu) == 2 and all(np.isscalar(x) for x in mu):
                cell["complex_mu"] = tuple(mu)
        self._frequency = float(frequency)
        if isinstance(workers, bool) or int(workers) != workers or workers < 1:
            raise ValueError("ESIM table workers must be a positive integer")
        self._workers = int(workers)
        self._values = {}
        self._direct = 0
        self._disk_hits = 0
        self._seconds = 0.0
        self._fill_seconds = 0.0

        solver_sources = [hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest()
                          for module in (esim_cell_problem, esim_depth)]
        identity = dict(schema=2, temperatures=self._t, fields=fields, cells=self._cells,
                        frequency=self._frequency, sources=solver_sources,
                        numpy=np.__version__, scipy=scipy.__version__)
        serialized = json.dumps(identity, default=_json_value, sort_keys=True,
                                separators=(",", ":"), allow_nan=False)
        self.cache_key = hashlib.sha256(serialized.encode()).hexdigest()
        self._path = None
        if cache_dir is not False:
            directory = _cache_dir() if cache_dir is None else Path(cache_dir)
            directory = directory.resolve()
            if any((parent / ".git").exists() for parent in (directory, *directory.parents)):
                raise ValueError("ESIM cache directory must be outside source checkouts")
            directory.mkdir(parents=True, exist_ok=True)
            self._path = directory / f"{self.cache_key}.sqlite3"
            self._read()

    def _read(self):
        with closing(sqlite3.connect(self._path)) as connection, connection:
            connection.execute("CREATE TABLE IF NOT EXISTS impedance "
                               "(i INTEGER, j INTEGER, re REAL, im REAL, PRIMARY KEY(i,j))")
            for i, j, real, imag in connection.execute("SELECT i,j,re,im FROM impedance"):
                if (0 <= i < len(self._t) and 0 <= j < len(self._h)
                        and real >= 0 and np.isfinite([real, imag]).all()):
                    self._values[i, j] = complex(real, imag)
                    self._disk_hits += 1

    def _solve(self, index):
        i, j = index
        cell = esim_cell_problem.ESIMCellProblemSolver(
            **self._cells[i], frequency=self._frequency)
        return _solve_cell(cell, self._fields[j])[0]

    def _fill(self, missing):
        if not missing:
            return
        started = time.perf_counter()
        if self._workers == 1 or len(missing) == 1:
            values = list(map(self._solve, missing))
        else:
            with ThreadPoolExecutor(max_workers=min(self._workers, len(missing))) as pool:
                values = list(pool.map(self._solve, missing))
        if self._path is not None:
            with closing(sqlite3.connect(self._path)) as connection, connection:
                connection.executemany("INSERT OR REPLACE INTO impedance VALUES (?,?,?,?)",
                                       [(i, j, z.real, z.imag)
                                        for (i, j), z in zip(missing, values)])
        self._values.update(zip(missing, values))
        self._direct += len(values)
        self._fill_seconds += time.perf_counter() - started

    def evaluate_impedance(self, temperatures, fields, frequency):
        """Return one impedance per matching temperature and field sample."""
        started = time.perf_counter()
        if not np.isclose(frequency, self._frequency, rtol=1e-8, atol=0):
            raise ValueError("ESIM table frequency differs from the coil frequency")
        temperatures = np.asarray(temperatures, dtype=float)
        fields = np.asarray(fields, dtype=float)
        if (temperatures.shape != fields.shape or temperatures.ndim != 1
                or not np.isfinite(temperatures).all() or not np.isfinite(fields).all()
                or np.any(temperatures < self._t[0]) or np.any(temperatures > self._t[-1])
                or np.any(fields < 0) or np.any(fields > self._fields[-1])):
            raise ValueError("ESIM lookup is outside the table grid")
        h = np.log(np.maximum(fields, self._fields[0]))
        i = np.searchsorted(self._t, temperatures, side="right").clip(1, len(self._t)-1)-1
        j = np.searchsorted(self._h, h, side="right").clip(1, len(self._h)-1)-1
        a = (temperatures-self._t[i]) / (self._t[i+1]-self._t[i])
        b = (h-self._h[j]) / (self._h[j+1]-self._h[j])
        corners = ((i, j, (1-a)*(1-b)), (i+1, j, a*(1-b)),
                   (i, j+1, (1-a)*b), (i+1, j+1, a*b))
        missing = sorted({(int(x), int(y)) for ii, jj, weights in corners
                          for x, y in zip(ii[weights != 0], jj[weights != 0])
                          if (x, y) not in self._values})
        self._fill(missing)
        output = np.zeros(temperatures.shape, dtype=complex)
        for ii, jj, weights in corners:
            active = weights != 0
            output[active] += weights[active]*np.array(
                [self._values[x, y] for x, y in zip(ii[active], jj[active])])
        self._seconds += time.perf_counter() - started
        return output

    def diagnostics(self):
        return {"computed_cells": self._direct, "loaded_cells": self._disk_hits,
                "fill_seconds": self._fill_seconds,
                "evaluation_seconds": self._seconds}

