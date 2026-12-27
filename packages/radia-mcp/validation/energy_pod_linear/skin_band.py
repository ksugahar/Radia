"""Compare fixed bulk and frequency-dependent surface bases in a skin-depth band."""
import numpy as np
from scipy.linalg import eigh
from scipy.interpolate import RegularGridInterpolator


def axis(length, intervals, half_slab=False):
    fraction = np.linspace(0, 1, intervals + 1)**3
    near = length*fraction if half_slab else 0.5*length*fraction
    edges = length-near[::-1] if half_slab else np.r_[near, length-near[-2::-1]]
    nodes = np.empty(2*len(edges)-1)
    nodes[::2] = edges
    nodes[1::2] = (edges[:-1]+edges[1:])/2
    stiffness = np.zeros((len(nodes), len(nodes)))
    mass = np.zeros_like(stiffness)
    for index, width in enumerate(np.diff(edges)):
        element = np.s_[2*index:2*index+3, 2*index:2*index+3]
        stiffness[element] += np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]])/(3*width)
        mass[element] += width*np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]])/30
    free = slice(None, -1) if half_slab else slice(1, -1)
    restricted_mass = mass[free, free]
    values, modes = eigh(stiffness[free, free], restricted_mass)
    return nodes, free, values, modes, modes.T @ restricted_mass, modes.T @ mass[free].sum(axis=1)


class Diffusion:
    """Unit boundary field, unit conductivity and permeability, collocated mean field."""

    def __init__(self, shape, cells):
        self.slab = len(shape) == 1
        self.volume = np.prod(shape)
        x, fx, kx, vx, mx, bx = axis(shape[0], cells, self.slab)
        self.axes, self.free, self.modes, self.transforms = [x], [fx], [vx], [mx]
        if self.slab:
            self.stiffness = kx
            load = bx
            distances = np.array([x[-1]-x[fx]])
        else:
            y, fy, ky, vy, my, by = axis(shape[1], cells)
            self.axes.append(y)
            self.free.append(fy)
            self.modes.append(vy)
            self.transforms.append(my)
            self.stiffness = (kx[:, None]+ky).ravel()
            load = np.outer(bx, by).ravel()
            xx, yy = np.meshgrid(x[fx], y[fy], indexing="ij")
            distances = np.array([xx, x[-1]-xx, yy, y[-1]-yy])
        self.distances = distances
        self.edge_count = len(distances)
        inverse = distances**-2
        self.partition = inverse / inverse.sum(axis=0)
        self.root = np.sqrt(self.stiffness)
        self.operator = 1/self.stiffness
        self.load = load/self.root

    def truth(self, frequency):
        return self.load/(1+frequency*self.operator)

    def admittance(self, frequency, state):
        return 1-frequency*(self.load @ state)/self.volume

    def surfaces(self, frequency):
        profiles = -self.partition*np.expm1(-np.sqrt(frequency)*self.distances)
        if self.slab:
            return self.root[:, None]*(self.transforms[0] @ profiles.T)
        mx, my = self.transforms
        return self.root[:, None]*np.column_stack([(mx @ edge @ my.T).ravel() for edge in profiles])

    def tensor_surface(self, frequency):
        """Single product of the slab envelopes, with zero trace on every edge."""
        assert not self.slab
        k = np.sqrt(frequency)
        factors = []
        for nodes, free, transform in zip(self.axes, self.free, self.transforms):
            a = -np.expm1(-k*nodes[free])
            b = -np.expm1(-k*(nodes[-1]-nodes[free]))
            factors.append(transform @ (a*b/(1+np.exp(-k*nodes[-1]))))
        return (self.root*np.outer(*factors).ravel())[:, None]

    def corner_field(self, frequency, state, half_size):
        x, y = self.axes
        vx, vy = self.modes
        nodes = np.ones((len(x), len(y)), dtype=complex)
        coefficients = (state/self.root).reshape(vx.shape[1], vy.shape[1])
        nodes[tuple(self.free)] -= frequency*(vx @ coefficients @ vy.T)
        delta = half_size/300
        probe = delta*np.array([[0.5, 0.5], [1, 1], [2, 2], [1, 2], [2, 1]])
        return RegularGridInterpolator((x, y), nodes)(probe)


def extend(basis, trial):
    vector = trial.astype(basis.dtype, copy=False)
    for _ in range(2):
        vector = vector - basis @ (basis.conj().T @ vector)
    norm = np.linalg.norm(vector)
    if norm <= 1e-11*np.linalg.norm(trial):
        return basis
    return np.column_stack((basis, vector/norm))


def shifted(model, shift, count):
    diagonal = 1+shift*model.operator
    root = np.sqrt(diagonal)
    basis = np.empty((len(root), 0))
    vector = model.load/root
    for _ in range(count):
        basis = extend(basis, vector)
        vector = (model.operator/diagonal)*basis[:, -1]
    return np.linalg.qr(basis/root[:, None], mode="reduced")[0]


def project(model, basis, frequency):
    port = basis.conj().T @ model.load
    pencil = basis.conj().T @ (model.operator[:, None]*basis)
    reduced = np.linalg.solve(np.eye(len(port))+frequency*pencil, port)
    state = basis @ reduced
    residual = model.load-(1+frequency*model.operator)*state
    return model.admittance(frequency, state), np.linalg.norm(residual)/np.linalg.norm(model.load), state


def report(model, frequencies, truth, basis, bulk, surfaces=None, residual_needed=False):
    if surfaces is None:
        values, vectors = eigh(basis.T @ (model.operator[:, None]*basis))
        modes = basis @ vectors
        port = modes.T @ model.load
        coordinates = port[:, None]/(1+values[:, None]*frequencies)
        response = 1-frequencies*(port @ coordinates)/model.volume
        state = modes @ coordinates[:, -1]
        residual = []
        if residual_needed:
            load_norm = np.linalg.norm(model.load)
            for index, frequency in enumerate(frequencies):
                projected = modes @ coordinates[:, index]
                error = model.load-(1+frequency*model.operator)*projected
                residual.append(np.linalg.norm(error)/load_norm)
        return summarize(response, truth, frequencies, basis.shape[1],
                         np.linalg.norm(bulk-basis @ (basis.T @ bulk), ord=2)), residual, state
    response, residual, ranks, leakage = [], [], [], []
    for index, frequency in enumerate(frequencies):
        active = basis
        if surfaces is not None:
            active = active.astype(complex)
            for edge in surfaces[index].T:
                active = extend(active, edge)
        admittance, defect, state = project(model, active, frequency)
        response.append(admittance)
        residual.append(defect)
        ranks.append(active.shape[1])
        leakage.append(np.linalg.norm(bulk-active @ (active.conj().T @ bulk), ord=2))
    return summarize(np.asarray(response), truth, frequencies, max(ranks), max(leakage)), residual, state


def summarize(response, truth, frequencies, rank, leakage):
    error = np.abs((response-truth)/truth)
    impedance_error = np.abs(truth/response-1)
    return dict(max_admittance_error=float(error.max()),
                max_impedance_error=float(impedance_error.max()),
                tail_error=float(error[-1]), min_admittance_real=float(response.real.min()),
                maximum_active_rank=rank, bulk_projection_defect=float(leakage),
                tail_slope=float(np.polyfit(np.log(frequencies[-8:].imag),
                                           np.log(np.abs(response[-8:])), 1)[0]))


def best(records):
    return min(records, key=lambda row: row["max_admittance_error"])


def demonstrate(shape, cells=26, count=121, budget=17, *, tensor_only=False):
    model = Diffusion(shape, cells)
    refined = Diffusion(shape, cells+20)
    half_size = shape[0] if model.slab else min(shape)/2
    skin_ratio = np.geomspace(0.03, 300, count)
    frequencies = 2j*(skin_ratio/half_size)**2
    full = np.asarray([model.admittance(f, model.truth(f)) for f in frequencies])
    finer = np.asarray([refined.admittance(f, refined.truth(f)) for f in frequencies])
    if tensor_only:
        zero = shifted(model, 0, budget-1)
        surfaces = [model.tensor_surface(s) for s in frequencies]
        target = model.corner_field(frequencies[-1], model.truth(frequencies[-1]), half_size)
        rows = []
        for rank in range(1, budget):
            basis = zero[:, :rank]
            metrics, _, state = report(model, frequencies, full, basis, basis, surfaces)
            prediction = model.corner_field(frequencies[-1], state, half_size)
            rows.append(dict(total=rank+1, **metrics, corner_max_relative=float(
                np.max(np.abs((prediction-target)/target)))))
        return dict(rows=rows, mesh_admittance_change=float(np.max(np.abs(full/finer-1))))
    shifts = np.r_[frequencies[0].imag/10,
                   np.geomspace(frequencies[0].imag, frequencies[-1].imag, 7),
                   frequencies[-1].imag*10]
    fixed = [shifted(model, s, budget) for s in shifts]
    zero = shifted(model, 0, budget)
    rows = []
    for size in range(2, budget+1):
        a, _, _ = report(model, frequencies, full, zero[:, :size], zero[:, :size])
        b = [dict(shift=float(shift), **report(model, frequencies, full, basis[:, :size],
                                              basis[:, :size])[0])
             for shift, basis in zip(shifts, fixed)]
        rows.append(dict(total=size, zero=a, shifted=b,
                         shifted_best_impedance=min(b, key=lambda item: item["max_impedance_error"]),
                         shifted_worst_impedance=max(b, key=lambda item: item["max_impedance_error"])))

    def greedy(k, surface_data=None):
        bulk = zero[:, :k]
        basis = bulk
        surface_count = model.edge_count if surface_data is not None else 0
        outputs, selections = [], []
        while basis.shape[1] + surface_count <= budget:
            result, residual, tail_state = report(model, frequencies, full, basis, bulk, surface_data,
                                                  residual_needed=True)
            size = basis.shape[1]+surface_count
            if size >= 2:
                outputs.append(dict(total=size, bulk=k, surfaces=surface_count,
                                    selected_omega=selections.copy(), **result))
                if surface_data is not None and not model.slab:
                    target = model.corner_field(frequencies[-1], model.truth(frequencies[-1]), half_size)
                    prediction = model.corner_field(frequencies[-1], tail_state, half_size)
                    outputs[-1]["corner_max_relative"] = float(
                        np.max(np.abs((prediction-target)/target)))
            if size == budget:
                break
            available = np.array(residual)
            for omega in selections:
                available[frequencies.imag == omega] = -np.inf
            for index in np.argsort(available)[::-1]:
                omega = float(frequencies[index].imag)
                if not np.isfinite(available[index]):
                    return outputs
                expanded = extend(basis, model.truth(omega))
                if expanded.shape[1] > basis.shape[1]:
                    basis = expanded
                    selections.append(omega)
                    break
            else:
                break
        return outputs

    surfaces = [model.surfaces(frequency) for frequency in frequencies]
    free_shift = [row for k in (1, 2) for row in greedy(k)]
    adaptive = [row for k in (1, 2, 3) for row in greedy(k, surfaces)]
    return {
        "omega": frequencies.imag.tolist(), "skin_ratio": skin_ratio.tolist(),
        "dofs": len(model.load), "fine_dofs": len(refined.load),
        "mesh_admittance_change": float(np.max(np.abs((full-finer)/finer))),
        "fine_tail_slope": float(np.polyfit(np.log(frequencies[-8:].imag),
                                          np.log(np.abs(finer[-8:])), 1)[0]),
        "budgets": rows, "greedy": free_shift,
        "surface": [row for row in adaptive if not row["selected_omega"]],
        "surface_greedy": [row for row in adaptive if row["selected_omega"]],
    }


def documentation(cases):
    lines = [
        "# Choosing snapshots across a thin-skin frequency band", "",
        "Keeping the zero-frequency Krylov modes preserves their low-frequency",
        "moments. Energy reorthogonalization keeps a well-conditioned basis,",
        "and fixed real Galerkin projection preserves a passive reduced pencil.",
        "Residual-greedy snapshots use that basis without requiring a tuned",
        "nonzero expansion point. Frequency-dependent surface modes extend",
        "the basis into the skin layer, with a different passivity guarantee.", "",
        "This band test uses the conducting part of the slab and rectangle as",
        "scalar diffusion domains, with unit field on the exposed surfaces.",
        "It has no exterior inductance or series resistance. The slab is symmetric",
        "about its centre. The rectangle receives the same boundary drive",
        "on all four edges. With s = jω the field is 1 − s x, where x solves",
        "(K + sS)x = b with zero trace, and b integrates the test functions.",
        "The admittance is the mean field and its reciprocal is the impedance.",
        "The reference uses tensor-product",
        "quadratic finite elements with grading toward the exposed surfaces.",
        "The fine-mesh change below quantifies spatial discretization.", "",
        "Frequencies use s = jω and sweep from L/δ = 0.03 to 300, with L the",
        "slab half-thickness or the rectangle's shorter half-side. Each",
        "fixed method uses one full-system solve per basis vector. The",
        "shift sweep includes seven in-band scales and two outside the band.",
        "Its budget applies separately at each shift. The best and worst",
        "rows summarize the whole sweep.",
        "Bulk Krylov vectors seed the greedy basis. Each new sample uses",
        "s = ω on the positive real axis corresponding to the largest",
        "energy-dual residual on the imaginary-axis grid. This keeps the",
        "fixed basis real and uses one solve per snapshot.", "",
        "A local planar field profile is exp(−(1+j)d/δ), with d the distance",
        "to a face. The solved variable represents the difference from the",
        "unit boundary field, so the snapshot uses one minus the profile.",
        "On the rectangle inverse-distance weights partition the four face",
        "profiles. It uses four face snapshots with no corner correction.",
        "At each frequency the surface snapshots are K-orthogonalized",
        "against the fixed modes before the small Galerkin solve. Fixed",
        "bulk modes remain in the space at every sample. The residual",
        "orthogonality argument retains their leading moments near zero.",
        "The harmonic operator is dissipative at each sample. A",
        "frequency-dependent basis does not itself give a fixed rational",
        "transfer or a passive Cauer realization. A fixed real Galerkin",
        "basis retains a Stieltjes transfer with a realizable ladder,",
        "even when its trial space comes from multiple frequencies. The",
        "fixed greedy spaces preserve the first 2k compliance moments from",
        "their k zero-frequency Krylov vectors. The normalized admittance",
        "multiplies the compliance by s and includes a constant, so it",
        "retains its DC value and the next 2k coefficients.", "",
        "Rows named CLN are Galerkin projections on orthogonalized Krylov",
        "vectors at the stated expansion point. No ladder network is computed.",
        "The headline uses maximum relative admittance error across the band.",
        "The lowest count is searched over the measured counts through seventeen.",
        "A dash means unavailable or unreached. Shifted CLN is shown at its",
        "best tested shift for the headline. The next table compares the",
        "fixed methods at matched solve budgets two through eight using impedance error.",
        "Errors use the modulus of the complex difference divided by the",
        "reference modulus. All thresholds are relative to the discrete model.", "",
        "| Case | Method | Min count at 1% | Min count at 0.1% | 2 | 3 | 4 |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    fixed_lines, shift_lines, notes = [], [], []
    for case, data in cases.items():
        methods = {
            "Zero-shift CLN": [dict(total=r["total"], **r["zero"]) for r in data["budgets"]],
            "Best shifted CLN": [dict(total=r["total"], **best(r["shifted"])) for r in data["budgets"]],
            "Bulk + greedy": data["greedy"],
            "Bulk + surface": data["surface"],
            "Bulk + surface + greedy": data["surface_greedy"],
        }
        for name, rows in methods.items():
            counts = [min((r["total"] for r in rows if r["max_admittance_error"] <= limit),
                          default="—") for limit in (0.01, 0.001)]
            errors = [min((r["max_admittance_error"] for r in rows if r["total"] == n),
                          default=None) for n in (2, 3, 4)]
            formatted = " | ".join(f"{100*error:.3g}%" if error is not None else "—"
                                   for error in errors)
            lines.append(f"| {case} | {name} | {counts[0]} | {counts[1]} | {formatted} |")
        for row in data["budgets"][:7]:
            size = row["total"]
            greedy = min(r["max_impedance_error"] for r in data["greedy"] if r["total"] == size)
            errors = [row[key]["max_impedance_error"]
                      for key in ("zero", "shifted_best_impedance", "shifted_worst_impedance")]
            formatted = " | ".join(f"{100*error:.3g}%" for error in (*errors, greedy))
            fixed_lines.append(f"| {case} | {size} | {formatted} |")
        for low, high in zip(data["budgets"][2]["shifted"], data["budgets"][6]["shifted"]):
            shift_lines.append(f'| {case} | {low["shift"]:.3e} | '
                               f'{100*low["max_impedance_error"]:.3g}% | '
                               f'{100*high["max_impedance_error"]:.3g}% |')
        last = data["budgets"][6]
        greedy_error = min(r["max_impedance_error"] for r in data["greedy"] if r["total"] == last["total"])
        shift_error = last["shifted_best_impedance"]["max_impedance_error"]
        comparison = "below" if greedy_error < shift_error else "above"
        notes.append(f'- {case.capitalize()} fine-mesh admittance changed by up to '
                     f'{100*data["mesh_admittance_change"]:.3g}%. The fine reference tail '
                     f'slope was {data["fine_tail_slope"]:.3f} in log magnitude versus log '
                     f'frequency. At count {last["total"]}, zero-shift CLN had '
                     f'{100*last["zero"]["tail_error"]:.3g}% tail admittance error and '
                     f'its tail slope was {last["zero"]["tail_slope"]:.3f}. '
                     f'Greedy impedance error was {100*greedy_error:.3g}%, {comparison} the '
                     f'best shifted result of {100*shift_error:.3g}%.')
        for name in ("Bulk + greedy", "Bulk + surface", "Bulk + surface + greedy"):
            optimum = best(methods[name])
            notes.append(f'- {case.capitalize()} {name.lower()} reached '
                         f'{100*optimum["max_admittance_error"]:.3g}% minimum whole-band '
                         f'admittance error at total count {optimum["total"]}.')
        if case == "rectangle":
            key = lambda r: r["corner_max_relative"]
            low, high = min(data["surface"], key=key), max(data["surface"], key=key)
            notes.append(f'- Rectangle corner pointwise field errors reached '
                         f'{100*low["corner_max_relative"]:.3g}% to '
                         f'{100*high["corner_max_relative"]:.3g}% across the surface-only '
                         'families at the highest frequency. The probes are within two '
                         'skin depths of one corner.')
    return lines + [
        "", "| Case | Solve budget | Zero CLN | Best shifted CLN | Worst shifted CLN | Bulk + greedy |",
        "|---|---:|---:|---:|---:|---:|", *fixed_lines, "",
        "| Case | Expansion point | Impedance error at 4 solves | At 8 solves |",
        "|---|---:|---:|---:|", *shift_lines, "", *notes, "",
        "The JSON includes every tested shift, greedy placement, bulk-subspace",
        "defect and minimum sampled real admittance. The half-power tail",
        "cannot be the large-frequency asymptote of a fixed finite rational",
        "ladder. This is visible here as the tail slope flattens or steepens",
        "as the finite model leaves its fitted frequency range.", "",
        "References", "",
        "- A. Kameari et al., Cauer Ladder Network Representation of Eddy-Current "
        "Fields for Model Order Reduction Using Finite-Element Method, IEEE "
        "Transactions on Magnetics (2018). [Paper](https://doi.org/10.1109/TMAG.2017.2743224)",
        "- S. V. Yuferev and N. Ida, Surface Impedance Boundary Conditions, CRC Press. "
        "[Book](https://www.routledge.com/Surface-Impedance-Boundary-Conditions-A-Comprehensive-Approach-1st-Edition/Yuferev-Ida/p/book/9781315219929)",
    ]
