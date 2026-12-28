# Python APIリファレンス

## インポート

```python
import ngsolve  # Must be imported first (loads shared libraries)
from radia.ams import (
    # Preconditioners (IC)

    # AMG/AMS Preconditioners
    AMGPreconditioner,            # Classical AMG (for H1)
    AMSPreconditioner,            # Real HCurl (magnetostatics)
    AMSPreconditionerImpl,        # Real AMS type (with Update())
    ComplexAMSPreconditioner,     # Complex Re/Im fused AMS
    ComplexAMSPreconditionerImpl, # Complex AMS type (with Update())
    HasAMS,                     # Check AMG/AMS availability

    # Iterative Solvers
    AMSSolver,      # Unified iterative solver (CG/COCR)
    AMSSolverResult,      # Solve result
    COCRSolver,            # COCR (complex symmetric systems, native C++)
    GMRESSolver,           # GMRES (non-symmetric systems, right-preconditioned)
)
```

## High-order AMS

`radia.ams.HighOrderAMS` solves complex symmetric HCurl eddy-current volume
forms of orders 1 through 3 on tetrahedral and prismatic meshes, including
mixed meshes. Use a plain complex HCurl space. The real curl and mass terms
and the imaginary conductive mass term must define a sectorial system. All imaginary material terms must have one sign throughout
the form, including when several terms share an integrator. Unsupported forms
can fail during setup. The sign check is not
complete: a successful setup does not confirm the material signs. Use fixed coefficients, homogeneous constraints and an
undeformed mesh. The solver checks curved geometry and rejects stale geometry.
`Iterations`, `TrueResidual` and the solve time describe the last solve attempt,
including failed attempts. The residual is NaN until measured.
The space may omit higher-order gradients, retain them in selected domains,
or retain them everywhere. For vector-potential-only eddy currents at
orders 1 through 3, keep them in conductors with `gradientdomains`.
Refining stretched tetrahedra through the skin depth alone can leave
significant errors in current density and total heat when gradients are
omitted. Check a reduced space against the full conductor space.

Assemble the form with full matrix storage (`symmetric=False`) and without
static condensation. Pass a finite scalar complex right-hand side on the
same space. The solver projects out constrained entries and checks the true
relative residual on the free unknowns of the original system. An
inconsistent source or a solve that misses the tolerance raises an exception.
Reassemble and construct a fresh solver after changing material coefficients,
the mesh, or constraints.

```python
from ngsolve import TaskManager
from radia.ams import HighOrderAMS

with TaskManager():
    form.Assemble()
    solver = HighOrderAMS(form, Tolerance=1e-8, MaxIterations=1000)
    solution.vec.data = solver.Solve(source.vec)
```

Reuse the solver for additional right-hand sides on the same assembled form.
`Iterations`, `TrueResidual`, and `Report` expose the latest solve statistics.
Surface and skeleton integrals, wrapped spaces, and other element types are
unsupported.

ファクトリ関数は `mat.IsComplex()` により行列の型（実数/複素数）を自動判定する。

---

## AMSSolver

```python
from radia.ams import AMSSolver

solver = AMSSolver(matrix, method="CG", freedofs=fes.FreeDofs(),
                   tol=1e-8, maxiter=500)
solution.data = solver * rhs
```

`method` は必須です。対称正定値系では `"CG"`、複素対称系では
`"COCR"` を指定します。エルミート正定値系の CG には
`conjugate=True` を指定します。`Solve(rhs, solution)` は初期値として
`solution` を使い、収束情報を返します。拘束された自由度の値は与えられた値として
保たれ、その寄与は右辺へ移されます。前処理付きの HCurl 系には
`AMSPreconditioner` と CG、スカラー H1 系には `AMGPreconditioner` と CG を使います。

## AMSSolverResult

求解結果を格納する構造体。

| フィールド | 型 | 説明 |
|-------|------|-------------|
| `converged` | `bool` | ソルバーが収束したかどうか |
| `iterations` | `int` | 反復回数 |
| `final_residual` | `float` | 最終相対残差 |
| `residual_history` | `list[float]` | 各反復における残差（`save_residual_history=True` の場合） |

```python
result = solver.Solve(f.vec, gfu.vec)
if result.converged:
    print(f"Converged in {result.iterations} iterations")
    print(f"Final residual: {result.final_residual:.2e}")
```

---

## AMSPreconditioner

実数HCurlシステム（静磁界のcurl-curl + 質量項）用のAMS前処理。

ヘッダオンリーC++実装。外部ライブラリ不要。
非線形ソルバー（Newton反復）に対応: `Update()` は幾何情報を保持しつつ、行列依存部分のみを再構築する。
構築と `Update()` は `TaskManager` の外で行う。既に構築済みの前処理の適用は
`TaskManager` 内で並列実行できる。誤って構築・更新すると `RuntimeError` になる。

### コンストラクタ

```python
pre = AMSPreconditioner(
    mat, grad_mat, freedofs=None,
    coord_x=[], coord_y=[], coord_z=[],
    cycle_type=1, print_level=0,
    subspace_solver=0, num_smooth=1)
```

| パラメータ | 型 | デフォルト | 説明 |
|-----------|------|---------|-------------|
| `mat` | `SparseMatrix` (real) | - | 実数SPD行列（curl-curl + 質量項） |
| `grad_mat` | `SparseMatrix` (real) | - | 離散勾配 G (HCurl -> H1) |
| `freedofs` | `BitArray` or `None` | `None` | 自由度 |
| `coord_x` | `list[float]` | `[]` | 頂点のx座標 |
| `coord_y` | `list[float]` | `[]` | 頂点のy座標 |
| `coord_z` | `list[float]` | `[]` | 頂点のz座標 |
| `cycle_type` | `int` | `1` | AMSサイクル型（1="01210", 7="0201020"） |
| `print_level` | `int` | `0` | 出力の詳細レベル |
| `subspace_solver` | `int` | `0` | 0=AMGPreconditioner, 1=SparseCholesky |
| `num_smooth` | `int` | `1` | l1-Jacobiスムージングのステップ数 |

### メソッド

| メソッド | 説明 |
|--------|-------------|
| `Update()` | 前処理を再構築する（幾何情報を保持し、行列依存部分のみ再計算） |
| `Update(new_mat)` | 新しい行列で前処理を再構築する |

### 使用例

```python
import radia.ams as ams
from ngsolve import *
from ngsolve.krylovspace import CGSolver

# Magnetostatic problem
fes = HCurl(mesh, order=1, nograds=True, dirichlet="outer")
G_mat, h1_fes = fes.CreateGradient()
coord_x = [mesh.ngmesh.Points()[i+1][0] for i in range(mesh.nv)]
coord_y = [mesh.ngmesh.Points()[i+1][1] for i in range(mesh.nv)]
coord_z = [mesh.ngmesh.Points()[i+1][2] for i in range(mesh.nv)]

a = BilinearForm(fes)
a += nu * curl(u) * curl(v) * dx + 1e-6 * u * v * dx
a.Assemble()

pre = ams.AMSPreconditioner(
    a.mat, G_mat, freedofs=fes.FreeDofs(),
    coord_x=coord_x, coord_y=coord_y, coord_z=coord_z)

inv = CGSolver(a.mat, pre, tol=1e-10, maxiter=500)
gfu.vec.data = inv * f.vec
```

### Newton反復での使用方法（非線形問題）

```python
pre = ams.AMSPreconditioner(a.mat, G_mat,
    freedofs=fes.FreeDofs(),
    coord_x=coord_x, coord_y=coord_y, coord_z=coord_z)

for k in range(max_newton):
    with TaskManager():
        a.Assemble()      # Reassemble matrix with B-H curve
    pre.Update(a.mat)     # Outside TaskManager; geometry retained
    with TaskManager():
        inv = CGSolver(a.mat, pre, tol=1e-8, maxiter=500)
        delta = inv * rhs
    gfu.vec.data += delta
```

---

## ComplexAMSPreconditioner

複素渦電流システム用のAMS前処理（Re/Im融合処理）。

ヘッダオンリーC++実装。外部ライブラリ不要。
Re/Im融合SpMVにより行列データを一度だけロードし、実部と虚部を同時に処理する。
対称前処理（l1-Jacobiスムーザ）-- **COCRSolverの使用を推奨**。
構築と `Update()` は `TaskManager` の外で行い、適用を含むCOCR求解だけを
`TaskManager` 内で実行する。

### コンストラクタ

```python
pre = ComplexAMSPreconditioner(
    a_real_mat, grad_mat, freedofs=None,
    coord_x=[], coord_y=[], coord_z=[],
    ndof_complex=0, cycle_type=1, print_level=0,
    correction_weight=1.0, subspace_solver=0, num_smooth=1)
```

| パラメータ | 型 | デフォルト | 説明 |
|-----------|------|---------|-------------|
| `a_real_mat` | `SparseMatrix` (real) | - | 実数SPD補助行列 (K + eps*M + \|omega\|*sigma*M) |
| `grad_mat` | `SparseMatrix` (real) | - | 離散勾配 G (HCurl -> H1) |
| `freedofs` | `BitArray` or `None` | `None` | 自由度 |
| `coord_x` | `list[float]` | `[]` | 頂点のx座標 |
| `coord_y` | `list[float]` | `[]` | 頂点のy座標 |
| `coord_z` | `list[float]` | `[]` | 頂点のz座標 |
| `ndof_complex` | `int` | `0` | 複素自由度数（0=行列の行数。他の値は行数と一致が必要） |
| `cycle_type` | `int` | `1` | AMSサイクル型（1="01210", 7="0201020"） |
| `print_level` | `int` | `0` | 出力の詳細レベル |
| `correction_weight` | `float` | `1.0` | 補正重み |
| `subspace_solver` | `int` | `0` | 0=AMGPreconditioner, 1=SparseCholesky |
| `num_smooth` | `int` | `1` | l1-Jacobiスムージングのステップ数 |

### メソッド

| メソッド | 説明 |
|--------|-------------|
| `Update()` | 前処理を再構築する（幾何情報を保持し、行列依存部分のみ再計算） |
| `Update(new_a_real)` | 新しい実数補助行列で前処理を再構築する |

### 使用例

```python
import radia.ams as ams

pre = ams.ComplexAMSPreconditioner(
    a_real_mat=a_real.mat, grad_mat=G_mat,
    freedofs=fes_real.FreeDofs(),
    coord_x=cx, coord_y=cy, coord_z=cz,
    ndof_complex=fes.ndof, cycle_type=1, print_level=0)

with TaskManager():
    inv = ams.COCRSolver(a.mat, pre, freedofs=fes.FreeDofs(),
                          maxiter=500, tol=1e-10)
    gfu.vec.data = inv * f.vec
```

### Newton反復での使用方法（非線形渦電流問題）

```python
pre = ams.ComplexAMSPreconditioner(a_real.mat, G_mat, ...)

for k in range(max_newton):
    with TaskManager():
        a_real.Assemble()
    pre.Update(a_real.mat)  # Outside TaskManager
    with TaskManager():
        inv = ams.COCRSolver(a_complex.mat, pre, tol=1e-10)
        delta = inv * rhs
    gfu.vec.data += delta
```

詳細は [compact_ams_cocr.md](compact_ams_cocr.md) を参照。

---

## HasAMS

AMG/AMSサポートが利用可能かどうかを確認する関数。

```python
ams.HasAMS()  # -> True if AMG/AMS support is available
```

---

## COCRSolver

COCR（Conjugate Orthogonal Conjugate Residual）ソルバー。ネイティブC++実装。
複素対称系（A^T=A、エルミートではない）に最適な短漸化式Krylovソルバー。

非共役内積（x^T y）を使用。
1反復あたりのコスト: 1回のMatVec + 1回の前処理適用（CGと同等）。

**参考文献**: Sogabe & Zhang (2007), J. Comput. Appl. Math., 199(2), 297-303.

### 使用法1: COCRSolver（外部前処理との組み合わせ）

NGSolveの `CGSolver` と同じインタフェース。AMS前処理等と組み合わせて使用する。

```python
import radia.ams as ams

inv = ams.COCRSolver(mat, pre, freedofs=fes.FreeDofs(),
                                    maxiter=500, tol=1e-8, printrates=False)
gfu.vec.data = inv * f.vec
print(f"COCR converged in {inv.iterations} iterations")
```

| パラメータ | 型 | デフォルト | 説明 |
|-----------|------|---------|-------------|
| `mat` | `BaseMatrix` | - | 複素対称行列 |
| `pre` | `BaseMatrix` | - | 前処理行列 |
| `freedofs` | `BitArray` or `None` | `None` | 自由度。`None` の場合は全自由度を対象とする |
| `maxiter` | `int` | `500` | 最大反復回数 |
| `tol` | `float` | `1e-8` | 収束判定閾値（相対残差） |
| `printrates` | `bool` | `False` | 収束情報の出力 |

### 使用法2: AMSSolver(method="COCR")

AMSSolver統合インタフェース経由。外部前処理は使わず、対角スケーリングを行う。

```python
solver = ams.AMSSolver(mat, method="COCR",
    freedofs=fes.FreeDofs(), tol=1e-10, maxiter=1000)
gfu.vec.data = solver * f.vec
result = solver.last_result
```

### プロパティ

| プロパティ | 型 | 説明 |
|----------|------|-------------|
| `iterations` | `int` | 実行された反復回数（COCRSolverのみ） |

### 収束判定基準

```
||rhs - A x|| / ||rhs|| <= tol
```
拘束されていない自由度について、渡された行列で計算した残差で判定する。
`maxiter` 以内に満たさない場合、漸化式が破綻した場合、丸め誤差のため `tol` に
届かない場合は例外を送出し、出力ベクトルには最後の反復解が残る。

### COCGについて

COCG（Conjugate Orthogonal CG）は `CGSolver(conjugate=False)` と数学的に等価である。
別個のクラスは提供していない。

```python
from ngsolve.krylovspace import CGSolver
inv = CGSolver(a.mat, pre, conjugate=False, maxiter=500, tol=1e-8)
```

---

## GMRESSolver

右前処理付きGMRES（Generalized Minimal Residual）ソルバー。ネイティブC++実装。
非対称行列に対応。前処理が非対称な場合に使用する。
収束判定と、届かない場合の例外は COCRSolver と同じ。

**注意**: 対称前処理（IC、AMS）の場合はCGまたはCOCRを推奨する。
GMRESは前処理が非対称な場合にのみ使用すること。

### コンストラクタ

```python
inv = ams.GMRESSolver(mat, pre, freedofs=None,
                                      maxiter=500, tol=1e-8,
                                      restart=30, printrates=False)
gfu.vec.data = inv * f.vec
print(f"GMRES converged in {inv.iterations} iterations")
```

| パラメータ | 型 | デフォルト | 説明 |
|-----------|------|---------|-------------|
| `mat` | `BaseMatrix` | - | 係数行列（対称/非対称） |
| `pre` | `BaseMatrix` | - | 右前処理行列 |
| `freedofs` | `BitArray` or `None` | `None` | 自由度。`None` の場合は全自由度を対象とする |
| `maxiter` | `int` | `500` | 最大反復回数 |
| `tol` | `float` | `1e-8` | 収束判定閾値（相対残差） |
| `restart` | `int` | `30` | リスタート周期 |
| `printrates` | `bool` | `False` | 収束情報の出力 |

### プロパティ

| プロパティ | 型 | 説明 |
|----------|------|-------------|
| `iterations` | `int` | 実行された反復回数 |

### 使用例

```python
import radia.ams as ams
from ngsolve.krylovspace import CGSolver

# AMG preconditioner + GMRES for a scalar H1 system
pre = ams.AMGPreconditioner(a.mat, freedofs=fes.FreeDofs())
inv = ams.GMRESSolver(a.mat, pre, freedofs=fes.FreeDofs(),
                       maxiter=500, tol=1e-10, restart=30)
gfu.vec.data = inv * f.vec
```

---

## AMGPreconditioner

古典的AMG（代数的マルチグリッド）前処理。H1 Poissonシステム用に設計されている。
PMIS粗視化 + 古典的補間 + l1-Jacobiスムージングを使用する。

AMSPreconditionerの内部で部分空間ソルバーとしても使用される。
H1有限要素によるSPD問題に対して単独で使用可能。

### コンストラクタ

```python
pre = AMGPreconditioner(mat, freedofs=None,
                                theta=0.25, max_levels=25,
                                min_coarse=50, num_smooth=1,
                                print_level=0)
```

| パラメータ | 型 | デフォルト | 説明 |
|-----------|------|---------|-------------|
| `mat` | `SparseMatrix` (real) | - | SPD行列 |
| `freedofs` | `BitArray` or `None` | `None` | 自由度 |
| `theta` | `float` | `0.25` | 強結合閾値 |
| `max_levels` | `int` | `25` | 最大レベル数 |
| `min_coarse` | `int` | `50` | 最粗レベルの最小自由度数 |
| `num_smooth` | `int` | `1` | スムージングステップ数 |
| `print_level` | `int` | `0` | 出力の詳細レベル |

### 使用例

```python
import radia.ams as ams
from ngsolve.krylovspace import CGSolver

pre = ams.AMGPreconditioner(a.mat, freedofs=fes.FreeDofs())
inv = CGSolver(a.mat, pre, tol=1e-10, maxiter=500)
gfu.vec.data = inv * f.vec
```
