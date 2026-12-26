# アルゴリズムリファレンス

## 1. BDDC (Balancing Domain Decomposition by Constraints)

### 1.1 概要

BDDCは大規模有限要素問題に対する**領域分割前処理**である [Dohrmann 2003]。
メッシュの各要素を「部分領域」として扱い、部分領域間の結合を**粗空間**を通じて処理する。
代数的定式化については [Mandel, Dohrmann, Tezaur 2005] を参照。

**特徴**:
- 反復回数がメッシュサイズ *h* にほぼ依存しない（スケーラブル）
- 要素行列から直接構築可能（組み立て済みの全体行列が不要）

**注意**: Radia AMSの独自BDDC実装は削除された。以下の記述はアルゴリズムの参考資料として残す。
代わりにNGSolve組込みBDDC (`a.mat.Inverse(fes.FreeDofs(), inverse="bddc")`) を使用すること。

### 1.2 自由度の分類

有限要素空間の自由度 (DOF) は以下の2種類に分類される:

| カテゴリ | 名称 | 役割 | NGSolve CouplingType |
|----------|------|------|---------------------|
| **Wirebasket** | 粗空間自由度 | 頂点および辺の自由度。全体的に結合 | `WIREBASKET_DOF` |
| **Interface** | 局所自由度 | 面および内部の自由度。各部分領域内で消去 | その他全て |

高次有限要素（次数2以上）では、wirebasket自由度は少数の低次自由度であり、
interface自由度が大多数を占める。BDDCの効率はこの階層構造に依存する。

### 1.3 要素レベルSchur補行列

各要素 *e* の剛性行列をwirebasket (w) とinterface (i) のブロックに分割する:

```
K^(e) = | K_ww  K_wi |
        | K_iw  K_ii |
```

**Schur補行列**（wirebasket上の等価行列）:

```
S^(e) = K_ww - K_wi * K_ii^{-1} * K_iw
```

**調和拡張**（wirebasketの値からinterfaceの値を復元）:

```
he^(e) = -K_ii^{-1} * K_iw
```

疑似コード:
```
K_ii_inv = LU_factorize(K_ii)   // PA=LU（部分ピボット付き）
he = -K_ii_inv * K_iw            // 調和拡張
S = K_ww + K_wi * he             // Schur補行列
```

### 1.4 重み付け

共有自由度（複数の要素に属する自由度）からの寄与を正しく分配するために、
**重み付け（平均化）**を適用する。

要素 *e* におけるinterface自由度 *k* の重み:

```
w_k^(e) = |K_ii^(e)(k,k)|   （K_ii対角成分の絶対値）
```

重みの正規化: 全要素の寄与を合計し、逆数をとる:

```
W_k = 1 / Sigma_e w_k^(e)
```

これらの正規化された重みを用いて、調和拡張、内部ソルブ、
調和拡張の転置の行列成分をスケーリングする。


### 1.5 粗空間ソルバー

全要素のSchur補行列から組み立てられた**wirebasket行列** S_global を
直接法で解く。

直接ソルバー（SparseCholesky、MKL PARDISOなど）を使用する。
wirebasket自由度の数は全自由度に比べて少ないため、
直接解法のコストは許容範囲内である。
NGSolve組込みBDDCでは、SparseCholeskyまたはPARDISOが粗空間ソルバーとして利用可能。

### 1.6 適用アルゴリズム（5ステップ）

BDDC前処理の適用は以下の5ステップで構成される。
入力 *r* は残差ベクトル、出力 *y* は前処理済みベクトルである。

```
ステップ1: y = r                              （コピー）
ステップ2: y += H^T * r                       （調和拡張の転置）
ステップ3: y_wb = S^{-1} * y_wb              （wirebasket成分に対する粗空間ソルブ）
ステップ4: y += K_inner * r                   （内部ソルブ: interface成分）
ステップ5: y = y + H * y                      （調和拡張）
```

ここで:
- H: 調和拡張行列（全要素のhe^(e)を重み付きで組み立て）
- H^T: その転置
- K_inner: 全要素のK_ii^{-1}を重み付きで組み立て

NGSolveでの使用例:
```python
# NGSolve組込みBDDC
inv = a.mat.Inverse(fes.FreeDofs(), inverse="bddc")
gfu.vec.data = inv * f.vec
```

---

## 5. CG法 (共役勾配法)

### 5.1 概要

対称正定値 (SPD) 行列に対する**前処理付き共役勾配 (PCG)** 法 [Hestenes, Stiefel 1952]。

**実装ファイル**: `solvers/cg_solver.hpp`

### 5.2 アルゴリズム

```
r_0 = b - A*x_0
z_0 = M^{-1} * r_0
p_0 = z_0

for k = 0, 1, 2, ...:
    alpha_k = (r_k, z_k) / (p_k, A*p_k)
    x_{k+1} = x_k + alpha_k * p_k
    r_{k+1} = r_k - alpha_k * A*p_k
    z_{k+1} = M^{-1} * r_{k+1}
    beta_k = (r_{k+1}, z_{k+1}) / (r_k, z_k)
    p_{k+1} = z_{k+1} + beta_k * p_k
```

### 5.3 複素対称行列のサポート

FEM行列は複素対称 (A^T = A) であり、**エルミートではない** (A^H != A)。
例: 渦電流方程式 curl-curl + i*sigma*mass。

この場合、内積は**非共役**でなければならない:

```
(a, b) = Sigma a_i * b_i       （非共役: 複素対称）
(a, b) = Sigma conj(a_i) * b_i  （共役: エルミート）
```

実装での切り替え:

```cpp
// iterative_solver.hpp: dot_product()
if (config_.conjugate)
    sum += std::conj(a[i]) * b[i];  // エルミート
else
    sum += a[i] * b[i];  // 複素対称（デフォルト）
```

これはNGSolveの`CGSolver(conjugate=False)`に対応する。

### 5.4 収束判定

相対残差ノルムにより収束を判定する:

```
||r_k|| / ||r_0|| < tol
```

追加機能:
- **最良結果の追跡**: 最良の解を保持し、収束しない場合にそれを返す
- **発散検出**: 残差が最良値の一定倍を超えた場合に早期終了
- **残差履歴**: 各反復での残差を記録

---

## 6. DenseMatrix LU逆行列

### 6.1 概要

小規模密行列のLU分解と逆行列計算。COO/CSR行列ビルダーの内部で使用される。
部分ピボット付きPA = LU分解を実行する。

**実装ファイル**: `core/dense_matrix.hpp`

### 6.2 置換行列の構築

部分ピボット付きLU分解は、行の交換を記録する置換ベクトル`piv[]`を生成する。
置換行列Pは以下のように構築される:

```
P[k, piv[k]] = 1   （正しい: PA = LU）
```

**注意**: `P[piv[k], k] = 1`はP^T（転置）であり、誤りとなる。
この区別は対角優位行列 (H1) ではほとんど影響しないが、
非自明なピボットを持つ行列 (HCurl) では決定的に重要となる。

```cpp
// dense_matrix.hpp: invert()
DenseMatrix inv(n, n);
for (index_t k = 0; k < n; ++k) {
    inv(k, piv[k]) = Scalar(1);  // P[k, piv[k]] = 1
}
```

### 6.3 逆行列計算の3段階

```
1. LU分解: PA = LU（部分ピボット）
2. 前進代入: L * Y = P（Pは置換行列）
3. 後退代入: U * X = Y -> X = A^{-1}
```

---

## 7. コード起源と貢献者

ngsolve-ams は複数の研究者のコードを統合・拡張している。

### 7.1 起源マッピング

| コンポーネント | 起源 | 原著者 | 元のファイル (JP-MARs/sparseSolv) |
|---|---|---|---|
| CG反復ソルバー | 佐藤 | 佐藤 (tsato) | `MatSolvers_ICCG.cpp` |
| IC分解および逐次前進/後退代入 | 佐藤 | 佐藤 (tsato) | `MatSolvers_ICCG.cpp` |
| ABMC順序付け | 比留間 | 比留間慎吾 | `MatSolvers_ABMCICCG.cpp` |
| ABMC並列IC分解および並列前進/後退代入 | 比留間 | 比留間慎吾 | `MatSolvers_ABMCICCG.cpp` |
| IC-MRTR反復 | 円谷 -> 佐藤 | 円谷友紀（理論）、佐藤（実装） | `MatSolvers_ICMRTR.cpp` |

### 7.2 元のコード

- **円谷のコード**: IC-MRTR反復公式のリファレンス実装（C言語、1始まりインデックス）。
  シフトパラメータ付きIC分解のauto_shiftループ（gamma = 1.05、+0.05刻み）はこのコードに由来する

- **JP-MARs/sparseSolv**: `https://github.com/JP-MARs/sparseSolv`
  - 佐藤 (tsato) による疎行列ソルバーフレームワーク（C++、Eigenベース）
  - 比留間によりABMC並列化を追加
  - ngsolve-sparsesolvのfork元

### 7.3 ngsolve-amsでの拡張

fork後に追加された機能:

| 機能 | 説明 |
|---|---|
| IC自動シフト | 半正定値行列に対する自動シフト調整 |
| 対角スケーリング | DAD変換による条件数改善 |
| 零対角処理 | curl-curl行列の零対角自由度のサポート |
| 複素対称サポート | COCG / 複素対称CG |
| NGSolve統合 | pybind11モジュール、BaseMatrix互換性 |

---

## 8. AMS + COCR（複素渦電流問題向け）

### 8.1 概要

AMSは、Hiptmair-Xu (2007) による**Auxiliary Space Preconditioning**法の
ヘッダオンリーC++実装である。外部ライブラリは不要で、NGSolve TaskManagerを用いて並列化する。

**特徴**:
- HCurl有限要素によるcurl-curl + mass問題に特化（実数・複素数の両方をサポート）
- 離散勾配行列Gと頂点座標のみが必要（要素行列は不要）
- 補助空間ソルバーとしてAMGPreconditioner（古典的AMG）を使用
- `Update()`は非線形ソルバー（Newton反復）をサポート: 幾何情報を保持し、行列依存部分のみを再構築。ただし構築と `Update()` は `TaskManager` 外で行い、構築済み前処理の適用だけを内で並列実行する
- 実数の磁気静解析: `AMSPreconditioner` + CG
- 複素渦電流: `ComplexAMSPreconditioner` + COCR

**実装ファイル**: `preconditioners/compact_amg.hpp`, `compact_ams.hpp`, `complex_compact_ams.hpp`

詳細は[compact_ams_cocr.md](compact_ams_cocr.md)を参照。

### 8.2 AMS理論

HCurl空間のHelmholtz分解:

```
H(curl) = grad(H^1) + (H(curl) intersection ker(div))
```

curl-curl行列Kの核はgrad(H^1)勾配空間に含まれる。
AMSはこの空間分解を利用して、2つの補助空間で前処理を行う:

1. **G補正**（勾配補正）: grad(H^1)成分を`G * A_G^{-1} * G^T`で処理
2. **Pi補正**（Nedelec補間）: curl成分を`Pi * A_Pi^{-1} * Pi^T`で処理

ここで:
- G: 離散勾配行列 (HCurl -> H1)、`fes.CreateGradient()`で取得
- Pi: Nedelec補間行列、頂点座標 (x, y, z) から自動構築
- A_G, A_Pi: 補助空間上の粗格子行列（AMGPreconditionerによる近似逆行列）

### 8.3 複素渦電流への適用

複素対称系 A = K + jw*sigma*M に対しては、Re/Im分離を用いる。
AMS前処理は実数SPD補助行列 `A_real = K + eps*M + |w|*sigma*M_cond` から構築され、
同じAMSインスタンスが複素ベクトルの実部と虚部に適用される。

**Re/Im融合処理**: SpMVはメモリバンド幅律速であるため、行列データを1回ロードして
Re/Imを同時に処理することでバンド幅コストを半減させる。この最適化は
細レベルのスムーザ、残差計算、制限/延長、AMG Vサイクルの全レベル (DualMult) に適用される。

### 8.4 AMG粗格子構築の計算量

拡張補間（extended+i）は強結合を2段までたどって候補を求め、各行に最大4個の重みを保持する。セットアップ時間は強結合グラフと候補行の非零数に依存する。

### 8.5 推奨選択

| 条件 | 推奨 | 理由 |
|-----------|---------------|--------|
| H1/HCurl高次 (p>=3) | **BDDC**（NGSolve組込み） | h非依存の反復回数、高次で卓越 |
| HCurl磁気静解析（実数、p=1） | **AMS+CG** | AMS補助空間がcurl-curl零空間を処理 |
| HCurl非線形（Newton反復） | **AMS+CG** | `Update()`で前処理を再構築 |
| HCurl渦電流（大規模、p=1） | **AMS+COCR** | Re/Im融合 + AMS補助空間 |
| HCurl渦電流（中規模） | **BDDC+CG**（NGSolve組込み） | メモリ効率が良い、対称前処理 |

---

## 参考文献

1. C. R. Dohrmann,
   "A Preconditioner for Substructuring Based on Constrained Energy Minimization",
   *SIAM J. Sci. Comput.*, Vol. 25, No. 1, pp. 246-258, 2003.
   [DOI: 10.1137/S1064827502412887](https://doi.org/10.1137/S1064827502412887)

2. J. Mandel, C. R. Dohrmann, R. Tezaur,
   "An Algebraic Theory for Primal and Dual Substructuring Methods
   by Constraints",
   *Appl. Numer. Math.*, Vol. 54, No. 2, pp. 167-193, 2005.
   [DOI: 10.1016/j.apnum.2004.09.022](https://doi.org/10.1016/j.apnum.2004.09.022)

3. J. A. Meijerink, H. A. van der Vorst,
   "An Iterative Solution Method for Linear Systems of Which the
   Coefficient Matrix is a Symmetric M-Matrix",
   *Math. Comp.*, Vol. 31, No. 137, pp. 148-162, 1977.
   [DOI: 10.1090/S0025-5718-1977-0438681-4](https://doi.org/10.1090/S0025-5718-1977-0438681-4)

4. M. R. Hestenes, E. Stiefel,
   "Methods of Conjugate Gradients for Solving Linear Systems",
   *J. Research of the National Bureau of Standards*,
   Vol. 49, No. 6, pp. 409-436, 1952.
   [DOI: 10.6028/jres.049.044](https://doi.org/10.6028/jres.049.044)

5. T. Iwashita, H. Nakashima, Y. Takahashi,
   "Algebraic Block Multi-Color Ordering Method for Parallel
   Multi-Threaded Sparse Triangular Solver in ICCG Method",
   *Proc. IEEE IPDPS*, 2012.
   [DOI: 10.1109/IPDPS.2012.51](https://doi.org/10.1109/IPDPS.2012.51)

6. T. Tsuburaya, Y. Mifune, T. Iwashita, E. Takahashi,
   "Numerical Experiments on Preconditioned Iterative Methods Based on the MRTR Method",
   *IEEJ Technical Meeting on Static Apparatus*, SA-12-64, 2012.

7. T. Tsuburaya, Y. Okamoto, K. Fujiwara, S. Sato,
   "Improvement of the Preconditioned MRTR Method With Eisenstat's Technique
   in Real Symmetric Sparse Matrices",
   *IEEE Trans. Magnetics*, Vol. 49, No. 5, pp. 1641-1644, 2013.
   [DOI: 10.1109/TMAG.2013.2240283](https://doi.org/10.1109/TMAG.2013.2240283)

8. R. Hiptmair, J. Xu,
   "Nodal Auxiliary Space Preconditioning in H(curl) and H(div) Spaces",
   *SIAM J. Numer. Anal.*, Vol. 45, No. 6, pp. 2483-2509, 2007.
   [DOI: 10.1137/060660588](https://doi.org/10.1137/060660588)

9. T. V. Kolev, P. S. Vassilevski,
   "Parallel Auxiliary Space AMG for H(curl) Problems",
   *J. Comput. Math.*, Vol. 27, No. 5, pp. 604-623, 2009.

10. T. Sogabe, S.-L. Zhang,
    "A COCR method for solving complex symmetric linear systems",
    *J. Comput. Appl. Math.*, Vol. 199, No. 2, pp. 297-303, 2007.

11. E. Cuthill, J. McKee,
    "Reducing the Bandwidth of Sparse Symmetric Matrices",
    *Proc. 24th Nat. Conf. ACM*, pp. 157-172, 1969.
    [DOI: 10.1145/800195.805928](https://doi.org/10.1145/800195.805928)

## CPU auxiliary hierarchy

CPU AMS uses PMIS coarsening with extended+i interpolation in its auxiliary
algebraic multigrid hierarchies. Rows whose absolute row sum exceeds 0.9 times
the absolute diagonal and points without strong couplings stay on the current
level. Interpolation retains up to four weights per row and preserves their
sum unless the retained weights nearly cancel. Coarsening stops if the proposed grid retains more than
90 percent of the current rows. [Distance-two interpolation for parallel algebraic multigrid](https://doi.org/10.1002/nla.559)

Paired auxiliary cycles use hybrid l1 Gauss-Seidel on levels with blocks.
Single-right-hand-side auxiliary cycles and paired levels without blocks use
l1 Jacobi where no line smoother or coarse solve applies.
Small levels merge their blocks into one serial block. Hybrid l1 Gauss-Seidel updates rows in order within a block and uses values
from the start of the sweep across blocks. Coarse points inherit the block
and order of their fine-level points. The complex fine-level smoother uses
paired real and imaginary vectors, with forward and backward passes in each
sweep. Its gradient correction forms the restricted residual using the cached
product of the transposed gradient and the fine matrix.
[Multigrid Smoothers for Ultraparallel Computing](https://doi.org/10.1137/100798806)

A region without conductivity needs a small mass term for iterative convergence, because without it the system is singular.
