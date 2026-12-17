# 実践チュートリアル

コピー&ペーストですぐに実行できる完全な例題集です。各例題では、セットアップ時間、CG反復回数、
求解時間、および解の精度を出力します。

---

## 1. HCurl 静磁場 -- Compact AMS + CG（実数）

実数HCurl curl-curl問題に対してCompact AMS前処理を使用します。
AMS補助空間がcurl-curlの零空間を処理するため、
大規模問題ではメッシュサイズに対して反復回数が安定します。

```python
import time
import ngsolve
from ngsolve import *
from ngsolve.krylovspace import CGSolver
from netgen.occ import Box, Pnt
import radia.ams as ams

box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = box.GenerateMesh(maxh=0.3)

fes = HCurl(mesh, order=1, dirichlet="outer", nograds=True)
u, v = fes.TnT()
print(f"DOF: {fes.ndof}")

sigma_val = 1e-6
a = BilinearForm(fes)
a += InnerProduct(curl(u), curl(v)) * dx
a += sigma_val * InnerProduct(u, v) * dx
a.Assemble()

T = CF((y*(1-y)*z*(1-z), z*(1-z)*x*(1-x), x*(1-x)*y*(1-y)))
f = LinearForm(fes)
f += InnerProduct(T, curl(v)) * dx
f.Assemble()

# Reference solution
gfu_ref = GridFunction(fes)
gfu_ref.vec.data = a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * f.vec

# Discrete gradient matrix and vertex coordinates
G_mat, h1_fes = fes.CreateGradient()
coord_x = [mesh.ngmesh.Points()[i+1][0] for i in range(mesh.nv)]
coord_y = [mesh.ngmesh.Points()[i+1][1] for i in range(mesh.nv)]
coord_z = [mesh.ngmesh.Points()[i+1][2] for i in range(mesh.nv)]

# Compact AMS + CG
t0 = time.perf_counter()
pre = ams.AMSPreconditioner(
    a.mat, G_mat, freedofs=fes.FreeDofs(),
    coord_x=coord_x, coord_y=coord_y, coord_z=coord_z)
t_setup = time.perf_counter() - t0

gfu = GridFunction(fes)
inv = CGSolver(a.mat, pre, printrates=False, tol=1e-10, maxiter=500)
t0 = time.perf_counter()
with TaskManager():
    gfu.vec.data = inv * f.vec
t_solve = time.perf_counter() - t0

B_ref = curl(gfu_ref)
B = curl(gfu)
B_norm = sqrt(Integrate(InnerProduct(B_ref, B_ref), mesh))
B_err = sqrt(Integrate(InnerProduct(B - B_ref, B - B_ref), mesh)) / B_norm
print(f"AMS+CG: setup={t_setup:.3f}s, solve={t_solve:.3f}s, "
      f"iters={inv.iterations}, B error={B_err:.2e}")
```

---

## 2. Newton反復 -- Compact AMS + Update()

非線形HCurl問題に対するNewton反復。`Update()` は幾何情報（G行列、Pi行列）を保持し、
行列依存部分のみを再構築します。

```python
import radia.ams as ams
from ngsolve import *
from ngsolve.krylovspace import CGSolver
from netgen.occ import Box, Pnt

box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = box.GenerateMesh(maxh=0.4)

fes = HCurl(mesh, order=1, dirichlet="outer", nograds=True)
u, v = fes.TnT()

# Discrete gradient matrix and vertex coordinates (built only once)
G_mat, h1_fes = fes.CreateGradient()
coord_x = [mesh.ngmesh.Points()[i+1][0] for i in range(mesh.nv)]
coord_y = [mesh.ngmesh.Points()[i+1][1] for i in range(mesh.nv)]
coord_z = [mesh.ngmesh.Points()[i+1][2] for i in range(mesh.nv)]

# Initial: matrix assembly + AMS preconditioner construction
a = BilinearForm(fes)
a += InnerProduct(curl(u), curl(v)) * dx
a += 1e-6 * InnerProduct(u, v) * dx
a.Assemble()

f = LinearForm(fes)
f += CF((0, 0, 1)) * v * dx
f.Assemble()

pre = ams.AMSPreconditioner(
    a.mat, G_mat, freedofs=fes.FreeDofs(),
    coord_x=coord_x, coord_y=coord_y, coord_z=coord_z)

gfu = GridFunction(fes)

# Newton iteration (simplified: verifying constant iteration count on a linear problem)
for k in range(3):
    a.Assemble()          # Reassemble the matrix (in nonlinear cases, nu(B) changes)
    pre.Update(a.mat)     # Rebuild the preconditioner (geometry is retained)

    inv = CGSolver(a.mat, pre, tol=1e-10, maxiter=500)
    with TaskManager():
        gfu.vec.data = inv * f.vec
    print(f"Newton step {k}: {inv.iterations} iterations")
```

**要点**:
- `AMSPreconditioner` は1回だけ構築されます（幾何セットアップを含む）
- `Update(a.mat)` は行列依存部分のみを再構築するため、初回構築より高速です
- `ComplexAMSPreconditioner` も同様に `Update()` をサポートしています

---

## 3. HCurl 渦電流 -- Compact AMS + COCR（複素数）

複素数の渦電流問題に対して、Compact AMS前処理とCOCR（Conjugate Orthogonal Conjugate Residual）を使用します。COCRは複素対称系（A^T = A、エルミートではない）に最適なKrylovソルバーです。

### 実数補助行列 `a_real` が必要な理由

AMS（Auxiliary space Maxwell Solver）前処理は**実数演算**で動作します。複素システム行列 `K + j*omega*sigma*M` を直接処理することはできません。代わりに、複素演算子のスペクトル特性を捉える実数SPD（対称正定値）行列 `a_real` を別途構築します。AMS前処理はこの実数補助行列から構築され、COCRを通じて複素系に適用されます。

実数補助行列の式は以下の通りです:

```
a_real = K + eps*M + |omega|*sigma * M_cond
```

各項の意味:

- **K**（curl-curl剛性項）: `InnerProduct(curl(u), curl(v)) * dx` -- 主要な物理項
- **eps*M**（小さな正則化項）: `eps * InnerProduct(u, v) * dx`（eps ~ 1e-6）-- curl-curlの零空間（勾配場）を正則化し、行列を正定値にする
- **|omega|*sigma * M_cond**（導体質量項）: `|omega|*sigma * InnerProduct(u, v) * dx("conductor")` -- 導体領域に限定した質量項で、虚部 `j*omega*sigma*M` の**大きさ**に一致させ、前処理が導体領域における演算子のスペクトル挙動を反映するようにする

### 要件

- **`fes_real`**（非複素HCurl）をAMS前処理に使用する必要があります。**`fes`**（複素HCurl）はCOCRソルバーに使用します。両空間の`freedofs`は一致する必要がありますが、同じメッシュ上で同じ`order`、`dirichlet`、`nograds`設定で構築されるため、`fes_real.FreeDofs()`と`fes.FreeDofs()`は整合しています。
- **`nograds=True` は必須です**: 勾配DOFはAMSの勾配補正（離散勾配行列G）で既に処理されます。含めると冗長になり、条件数が悪化します。
- **`order=1` が現在の制限です**: Compact AMSは最低次Nedelec要素向けに設計されています。高次HCurl空間にはNGSolve BDDCを使用してください。
- **`TaskManager()` の範囲を分けます**: AMSの構築と `Update()` は外で行い、
  構築済み前処理を使うCOCR求解は内で並列実行します。構築・更新を内で呼ぶと
  `RuntimeError` になります。

### 完全な例題

```python
import time
import ngsolve
from ngsolve import *
from netgen.occ import Box, Pnt
import radia.ams as ams

# --- Mesh ---
box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = box.GenerateMesh(maxh=0.3)

# --- Physical parameters ---
omega = 2 * 3.14159265 * 50   # Angular frequency [rad/s] (50 Hz)
sigma = 1e6                    # Conductivity [S/m]
nu = 1.0                       # Reluctivity 1/mu (= 1/mu_0 for air, simplified here)

# --- Complex FE space (for the actual solve) ---
fes = HCurl(mesh, order=1, dirichlet="outer", nograds=True, complex=True)
u, v = fes.TnT()
print(f"DOF (complex): {fes.ndof}")

# --- Real FE space (for the AMS preconditioner) ---
fes_real = HCurl(mesh, order=1, dirichlet="outer", nograds=True)
u_r, v_r = fes_real.TnT()

# --- Complex system matrix: a = nu*curl-curl + j*omega*sigma*mass ---
a = BilinearForm(fes)
a += nu * InnerProduct(curl(u), curl(v)) * dx
a += 1j * omega * sigma * InnerProduct(u, v) * dx
a.Assemble()

# --- Real auxiliary matrix for AMS: a_real = nu*curl-curl + eps*mass + |omega|*sigma*mass ---
eps = 1e-6
a_real = BilinearForm(fes_real)
a_real += nu * InnerProduct(curl(u_r), curl(v_r)) * dx
a_real += eps * InnerProduct(u_r, v_r) * dx
a_real += abs(omega) * sigma * InnerProduct(u_r, v_r) * dx
a_real.Assemble()

# --- Right-hand side ---
f = LinearForm(fes)
f += CF((0, 0, 1)) * v * dx
f.Assemble()

# --- Reference solution (direct solver) ---
gfu_ref = GridFunction(fes)
gfu_ref.vec.data = a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * f.vec
B_ref = curl(gfu_ref)
B_norm = sqrt(abs(Integrate(InnerProduct(B_ref, B_ref), mesh)))

# --- Vertex coordinates for AMS ---
coord_x = [mesh.ngmesh.Points()[i+1][0] for i in range(mesh.nv)]
coord_y = [mesh.ngmesh.Points()[i+1][1] for i in range(mesh.nv)]
coord_z = [mesh.ngmesh.Points()[i+1][2] for i in range(mesh.nv)]

# --- Discrete gradient matrix ---
G_mat, h1_fes = fes_real.CreateGradient()

# --- Compact AMS preconditioner (build outside TaskManager) ---
t0 = time.perf_counter()
pre = ams.ComplexAMSPreconditioner(
    a_real.mat, G_mat, freedofs=fes.FreeDofs(),
    coord_x=coord_x, coord_y=coord_y, coord_z=coord_z)
t_setup = time.perf_counter() - t0

# --- COCR solve (complex symmetric Krylov solver) ---
gfu = GridFunction(fes)
solver = ams.AMSSolver(a.mat, method="COCR", pre=pre,
                               freedofs=fes.FreeDofs(), tol=1e-10,
                               maxiter=500)
t0 = time.perf_counter()
with TaskManager():
    gfu.vec.data = solver * f.vec
t_solve = time.perf_counter() - t0

iters = solver.last_result.iterations
B = curl(gfu)
B_err = sqrt(abs(Integrate(InnerProduct(B - B_ref, B - B_ref), mesh))) / B_norm
sol_norm = sqrt(abs(Integrate(InnerProduct(gfu, gfu), mesh)))
print(f"AMS+COCR: setup={t_setup:.3f}s, solve={t_solve:.3f}s, "
      f"iters={iters}, B error={B_err:.2e}, ||u||={sol_norm:.6e}")
```

### ユーティリティ: 頂点座標の抽出

AMS前処理には頂点座標が必要です。以下は再利用可能なコードスニペットです:

```python
def get_vertex_coords(mesh):
    """Extract vertex coordinates from an NGSolve mesh for AMS preconditioner."""
    coord_x = [mesh.ngmesh.Points()[i+1][0] for i in range(mesh.nv)]
    coord_y = [mesh.ngmesh.Points()[i+1][1] for i in range(mesh.nv)]
    coord_z = [mesh.ngmesh.Points()[i+1][2] for i in range(mesh.nv)]
    return coord_x, coord_y, coord_z
```

注意: NGSolveの`mesh.ngmesh.Points()`は**1始まりのインデックス**（インデックス0は無効）であるため、ループは`i+1`から始まります。

---

## 8. ソルバー選択ガイド

| 問題の特性 | 推奨手法 | 理由 |
|-----------|---------|------|
| HCurl 静磁場（実数、大規模） | **Compact AMS+CG** | AMS補助空間がcurl-curlの零空間を処理 |
| HCurl 静磁場（非線形） | **Compact AMS+CG** | `Update()` がNewton反復をサポート |
| HCurl 渦電流（複素数、大規模） | **Compact AMS+COCR** | Re/Im融合とAMS補助空間処理 |
| HCurl curl-curl（実数、中規模） | **CG + AMS** | HCurl補助空間 |
| H1 | **CG + AMG** | スカラーH1 |
| HCurl 渦電流（小〜中規模） | **AMS + COCR** | 複素対称行列をサポート |
| 小規模（DOF < 1000） | 直接法（`sparsecholesky`） | 反復法のオーバーヘッドが大きすぎる |

### HCurl問題におけるソース項の設定

HCurl（curl-curl）問題では、右辺のソース項が離散的にdiv-freeでない場合、
反復ソルバーが収束しないことがあります:

| ソースの設定 | 離散的にdiv-free | 収束性 |
|-------------|-----------------|--------|
| `int J . v dx`（直接） | 保証されない | 収束しない場合がある |
| `int T . curl(v) dx`（curlベース） | 保証される | 常に収束 |
| Helmholtz補正後のJ | 保証される | 常に収束 |

渦電流問題では、i*sigma項が自然に正則化を与えるため、この問題は発生しません。
