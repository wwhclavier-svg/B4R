(* ::Package:: *)
(* BootstrapPhaseSpace.wl — PhaseSpace Reduction Bootstrap 核心实现 *)
(* 基于 ReductionBootstrap-PhaseSpace.md 的算法纲领 *)

BeginPackage["BootstrapForReduction`PhaseSpace`"]

(* 公开接口 *)
CyclicVector::usage = "CyclicVector[A, s] 从 DE 矩阵 A(s) 构造标量微分算子 L = Σ ℓ_k ∂_s^k，返回 {ℓ_0, ..., ℓ_N}（系数列表，ℓ_N 为首项）。";
CandidateSingularities::usage = "CandidateSingularities[A, s] 用 cyclic vector 方法提取候选极点集，返回 {有限极点列表, 无穷远分类}。";
LocalExponents::usage = "LocalExponents[A, s, s0] 在 s=s0 处计算局部指数多重集。返回 {指数列表, 共振信息}。";
FundamentalJet::usage = "FundamentalJet[A, s, s0, order] 在 s=s0 处计算基本解矩阵 S(s) 的 jet 到指定阶。";
AdmissibleTailSpace::usage = "AdmissibleTailSpace[A, s, s0, Kmax] 计算可允 Laurent 尾的零空间。返回 {稳定阶 K_a, 可允空间基}。";
TailSpaceAtOrder::usage = "TailSpaceAtOrder[A, s, s0, m, opts] 计算 V_a^(m): 目标奇异阶 ≤ m 时的可允尾空间 (V-滤过层)。m=0 即原始 V_a; m 增大删去 ℓ≤m 的 jet 消去行。仅 spurious 点 (W 解析)。";
(* 2026-08-10 修复: InfinityDegreeBound 原为 Private 未导出 (文档列为公开接口),
   补 usage 导出。 *)
InfinityDegreeBound::usage = "InfinityDegreeBound[A, s] 由 s=∞ 处局部指数给出约化系数多项式部分的次数上界 d∞。";
BootstrapAnsatz::usage = "BootstrapAnsatz[A, s] 运行完整 bootstrap，返回约化系数的拟设。";
BootstrapSummary::usage = "BootstrapSummary[ansatz] 打印 Bootstrap 结果摘要。";

Begin["`Private`"]

(* FIDev` 单上下文, 由 FIDev.wl 统一加载 *)

(* ============================================================ *)
(* 工具: 从 A(s) 提取有理函数的分子分母                              *)
(* ============================================================ *)

(* 提取矩阵 A(s) 中所有有理函数的极点 *)
MatrixPoles[A_, s_] := Module[{entries, denoms, poles},
    entries = Flatten[A];
    denoms = Denominator /@ Together /@ entries;
    poles = Union[Flatten[
        Quiet[s /. Solve[# == 0, s] & /@ DeleteCases[denoms, 1 | _Integer]]
    ]];
    If[Head[poles] === Symbol, poles = {}];
    Select[poles, Head[#] =!= Select &]
];

(* ============================================================ *)
(* 第 1 步: Cyclic Vector — 从一阶矩阵系统提取标量 ODE               *)
(* ============================================================ *)
(*
   约定: dJ/ds = A·J (列向量), J 是 N×1 主积分向量。
   对 y = e₁ᵀ·J (第一分量)，递推计算:
     w₀ = e₁ᵀ
     w_{k+1} = w_k' + w_k·A
   然后求 w₀, ..., w_N 在 Q(s) 上的线性依赖:
     Σ_{k=0}^N ℓ_k(s) w_k = 0
   得到标量 ODE: Σ ℓ_k y^{(k)} = 0
*)

CyclicVector[A_, s_Symbol] := Module[{
    Nn, w, M, nullvec, i, k, coeffs
},
    Nn = Length[A];
    If[Nn == 0, Return[{}]];

    (* 递推计算 w_k (行向量) *)
    w[0] = UnitVector[Nn, 1];  (* e₁ᵀ *)
    For[k = 1, k <= Nn, k++,
        w[k] = Together[D[w[k-1], s] + w[k-1] . A];
    ];

    (* 构造 (N+1) × N 矩阵 M, 第 k 行 = w_k *)
    M = Table[w[k], {k, 0, Nn}];

    (* 求 M 的左零空间: find {ℓ₀,...,ℓ_N} such that Σ ℓ_k w_k = 0 *)
    (* 左零空间 = NullSpace[Mᵀ] (M 是 (N+1)×N).
       2026-08-10 修复: 原代码 NullSpace[M][[1]] 取的是右零空间,
       对 N=1 (2×1 矩阵) 返回 {} → Part::partw, 破坏 1×1 族的
       CandidateSingularities。改用转置后 bub0 等 1-master 族正常。 *)
    If[MatrixRank[M] < Nn + 1,
        (* 存在线性关系, 取一个 *)
        nullvec = NullSpace[Transpose[M]][[1]];
        Return[nullvec]
    ];

    (* 一般情形的 Cylic Vector: w₀,...,w_{N-1} 线性无关, w_N 可表达 *)
    (* 解 ℓ_k: ℓ_N = 1, 前 N 个系数由 w_N = -Σ_{k=0}^{N-1} ℓ_k w_k *)
    coeffs = LinearSolve[Transpose[Table[w[k], {k, 0, Nn-1}]], -w[Nn]];
    coeffs = Append[coeffs, 1];  (* ℓ_N = 1 *)
    Return[coeffs]
];

(* ============================================================ *)
(* 第 1 步续: 候选极点集                                            *)
(* ============================================================ *)
(*
   从标量 ODE Σ ℓ_k y^{(k)} = 0 提取:
   - 有限极点: 分母零点 (ℓ_k 的极点的并集)
   - 同时也直接取 A(s) 的极点作为交叉验证
*)

CandidateSingularities[A_, s_Symbol] := Module[{
    polesFromA, cycCoeffs, singSet, leadingCoeffZeros
},
    (* 从 A 直接提取极点 *)
    polesFromA = MatrixPoles[A, s];

    (* 从 cyclic vector 提取 *)
    cycCoeffs = CyclicVector[A, s];
    If[cycCoeffs === {} || Length[cycCoeffs] == 0,
        Return[{polesFromA, "∞ (Fuchsian?)"}]
    ];

    (* 首项系数零点 *)
    leadingCoeffZeros = Quiet[s /. Solve[cycCoeffs[[-1]] == 0, s]];
    If[!ListQ[leadingCoeffZeros],
        leadingCoeffZeros = If[leadingCoeffZeros === s, {}, {leadingCoeffZeros}]];
    leadingCoeffZeros = Select[leadingCoeffZeros,
        Head[#] =!= Select && FreeQ[#, $d | Unevaluated[d]] &];

    (* 取并集 *)
    singSet = Union[polesFromA, leadingCoeffZeros];
    singSet = Select[singSet, Head[#] =!= Select &]; (* filter non-solution junk *)

    {singSet, "∞"}
];

(* ============================================================ *)
(* 第 2 步: 局部指数 (Frobenius 分析)                               *)
(* ============================================================ *)
(*
   在 s=s0 处做 indicial 分析。
   对于 Fuchsian 奇点 (A(s) 有单极点): A(s) ~ R/(s-s0) + ...
   局部指数 = R 的本征值。
   对于 s=∞: 做变换 t=1/s, Ã(t) = -A(1/t)/t²。
*)

LocalExponents[A_, s_Symbol, s0_] := Module[{
    R, evals, Nn
},
    Nn = Length[A];
    If[Nn == 0, Return[{{}, {}}]];

    If[s0 === Infinity || s0 === ∞,
        (* 无穷远点: t = 1/s *)
        Module[{t, Atilde},
            Atilde = Together[(-A /. s -> 1/t) / t^2];
            R = Limit[t * Atilde, t -> 0];
            If[!MatrixQ[R],
                R = Coefficient[Atilde, t, -1];
            ];
            evals = Eigenvalues[R];
            Return[{evals, {}}]
        ]
    ];

    (* 有限点: 提取留数矩阵 *)
    R = Limit[(s - s0) * A, s -> s0];
    If[!MatrixQ[R] || Max[Abs[Flatten[R]]] == 0,
        (* 正则点 — 无极点 *)
        Return[{{}, {}}]
    ];

    evals = Eigenvalues[R];
    {evals, {}}
];

(* ============================================================ *)
(* 第 2 步续: 基本解矩阵 jet S_a(s)                                 *)
(* ============================================================ *)
(*
   在 Fuchsian 奇点 s=s0 附近: J(s) = S(s)·(s-s0)^R, S 解析。
   对 S(s) 的展开系数，递推求解:
     R·S_0 - S_0·R = 0 (平凡, S_0=I 成立)
     S_1·(R+k) - R·S_1 = (A 展开的第 1 项)  (Sylvester 方程)
   简化: 对 N=1 直接展开; 对 N>1 用 Frobenius 级数法。
*)

FundamentalJet[A_, s_Symbol, s0_, order_Integer] := Module[{
    Nn, R, Aexpansion, S, k
},
    Nn = Length[A];
    If[Nn == 0, Return[{}]];

    If[s0 === Infinity || s0 === ∞,
        (* 暂不实现 *)
        Return[IdentityMatrix[Nn]]
    ];

    (* 提取留数矩阵 *)
    R = Limit[(s - s0) * A, s -> s0];
    If[!MatrixQ[R] || Max[Abs[Flatten[R]]] == 0,
        Return[Table[IdentityMatrix[Nn], {order + 1}]]
    ];

    (* 展开 A(s) = R/(s-s0) + A₀ + A₁(s-s0) + ... *)
    Aexpansion = Table[
        SeriesCoefficient[A - R/(s - s0), {s, s0, k}],
        {k, 0, order}
    ];

    (* 递推求 S_k: S₀ = I, 后续从 (S' + S·A)·(s-s0)^R 的展开得到 *)
    (* 简化: 对于 N=1 直接计算 *)
    If[Nn == 1,
        Module[{res = R[[1,1]], sexp = {}},
            (* S(s) = exp(∫ (A - res/(s-s0)) ds) *)
            (* 直接积分: A - res/(s-s0) 在 s=s0 解析 *)
            sexp = Table[
                SeriesCoefficient[A[[1,1]] - res/(s - s0), {s, s0, k}]/(k+1),
                {k, 0, order}
            ];
            (* S(s) = exp(Σ a_k (s-s0)^{k+1} / (k+1)) *)
            (* 用级数展开 *)
            Return[Series[Exp[Sum[sexp[[k+1]]*(s-s0)^(k+1), {k, 0, order}]], {s, s0, order}]]
        ]
    ];

    (* N>1: Frobenius 级数递推 S(s) = Σ S_k (s-s0)^k *)
    (* J = S·(s-s0)^R 代入 dJ/ds = A·J, 右乘 (s-s0)^{-R} 得
       S' + S·R/(s-s0) = A·S, 逐阶:
       k=0: [S₀, R] = 0  ⟹  S₀ = I
       k≥1: S_k·(R + kI) - R·S_k = Σ_{m=0}^{k-1} A_m·S_{k-1-m}  (Sylvester)
       Sylvester 算子在 E_ij 方向本征值为 k + λ_j - λ_i:
       λ_i - λ_j = k (整数共振) 且右端不相容 ⟹ 无解 ⟹ 基本解含 log 项
       ⟹ 该点是真奇点而非表观奇点, 返回 $Failed (2026-08-11)。
       2026-08-11 修复: 原右端 A_{k-1}S_{k-1} - Σ S_j·A_{k-j} 项与乘积
       顺序均错 (k≥2 不正确), Kronecker 形式亦与 Flatten 行主序不匹配
       (仅对称 R 碰巧正确); 此前 Sjet 未被下游使用, 无历史影响。 *)
    Module[{Scoeffs, rhs, k, m, eq, sol},
        Scoeffs = Table[Null, {order + 1}];
        Scoeffs[[1]] = IdentityMatrix[Nn];  (* S₀ = I *)

        Catch[
            Do[
                rhs = Sum[Aexpansion[[m + 1]] . Scoeffs[[k - m]], {m, 0, k - 1}];

                (* Sylvester: X·(R+kI) - R·X = rhs
                   行主序 vec: vec(A·X·B) = (A ⊗ Bᵀ)·vec(X) *)
                eq = KroneckerProduct[IdentityMatrix[Nn],
                         Transpose[R + k*IdentityMatrix[Nn]]] -
                     KroneckerProduct[R, IdentityMatrix[Nn]];
                sol = Quiet[LinearSolve[eq, Flatten[rhs]]];
                If[Head[sol] =!= List, Throw[$Failed]];  (* 共振不相容 → log *)
                Scoeffs[[k + 1]] = ArrayReshape[sol, {Nn, Nn}];
            , {k, 1, order}];

            Scoeffs
        ]
    ]
];

(* ============================================================ *)
(* 第 3 步: 可允 Laurent 尾空间                                     *)
(* ============================================================ *)
(*
   对于候选极点 s0, 求使得 c(s)·J(s) 正则 (或具有允许奇异性) 的
   约化系数 c(s) 的 Laurent 尾。

   c(s) = Σ_{k=1}^K c_k/(s-s0)^k
   J(s) ~ (s-s0)^{λ} (允许的局部行为)
   c·J regular ⟹ Σ_k c_k (s-s0)^{λ-k} 无负幂 ⟹ c_k = 0 for k > ⌊λ⌋?

   对多分量: c = {c₁,...,c_N}, 每个 c_i 有 Laurent 尾,
   c·J = Σ_i c_i J_i 需正则。
*)

(* ============================================================ *)
(* BuildTailConstraints: 构建消去矩阵（逐阶, jet 版）                  *)
(* ============================================================ *)
(* 在候选奇点 s0 处, c(s)·J(s) 的 Laurent 展开不含禁区幂次。           *)
(*                                                                    *)
(* J = S(s)·(s-s0)^R。spurious 情形 (R 可对角化, 谱 λ_i ∈ ℤ_{≥0},     *)
(* 无 log): W(s) := S(s)·(s-s0)^R = Σ_n W_n (s-s0)^n 解析, 其中        *)
(*   (s-s0)^R = Σ_q (s-s0)^q U_q  (U_q = q-本征子空间谱投影),          *)
(*   W_n = Σ_{q=0}^{min(n,λmax)} S_{n-q}·U_q .                        *)
(* c(s)·J(s) 解析 ⟺ c(s)·W(s) 无负幂 ⟺ 对每个 ℓ ≥ 1:                  *)
(*   Σ_{k=ℓ}^{K} c_k·W_{k-ℓ} = 0   (Nn 维行向量方程)                  *)
(* 变量序: (分量 i, 极点阶 k) ↦ (i-1)*K + k。                          *)
(*                                                                    *)
(* N=1 检验: W_n = S_{n-λ}, 约束在 K = λ+1 处给出 c_{λ+1} = 0,        *)
(* K_a = λ, 与旧逐分量界一致; N>1 时本版严格强于旧逐分量界              *)
(* (旧界把 λ_i 绑定到分量 i, 非对角 R 下空间本身都错)。                 *)
(* 2026-08-11 实现 (此前 SjetList 是死参数, 用逐分量本征值界近似)。     *)
(* ============================================================ *)

BuildTailConstraints[Nn_Integer, K_Integer, SjetList_, R_,
                      evals_List, isSpurious_:True] := Module[{
    vdim = Nn * K, lamInt, P, Pinv, Uproj, Wjet, rows, l, i, j, k, row
},
    If[K <= 0, Return[{{}, Range[vdim]}]];

    (* 物理奇点: 无 D-module 约束 *)
    If[!isSpurious, Return[{ConstantArray[0, {0, vdim}], Range[vdim]}]];

    (* 谱投影 U_q *)
    lamInt = Round[Re[N[evals]]];
    P = Transpose[Eigenvectors[R]];  (* 列 = 本征矢 *)
    Pinv = Inverse[P];
    Uproj[q_] := P . DiagonalMatrix[Boole[Thread[lamInt == q]]] . Pinv;

    (* W(s) 的 jet 到 K-1 阶 *)
    Wjet = Table[
        Sum[If[n - q >= 0 && n - q < Length[SjetList],
                SjetList[[n - q + 1]] . Uproj[q],
                ConstantArray[0, {Nn, Nn}]],
            {q, 0, Max[lamInt]}],
        {n, 0, K - 1}];

    (* 消去矩阵: 行 (ℓ, j): Σ_{k≥ℓ, i} (W_{k-ℓ})_{ij} c_{i,k} = 0 *)
    rows = Flatten[Table[
        row = ConstantArray[0, vdim];
        Do[
            If[k >= l,
                row[[(i-1)*K + k]] = Wjet[[k - l + 1, i, j]]];
        , {i, Nn}, {k, K}];
        row
    , {l, K}, {j, Nn}], 1];

    {rows, Range[vdim]}
];

(* ============================================================ *)
(* 第 3 步: 可允 Laurent 尾空间（完整实现）                           *)
(* ============================================================ *)
(*
   在候选奇点 s0 处, 约化系数 c_i(s) 的 Laurent 尾必须使
   c(s)·J(s) 实现模允许的局部行为。

   逐阶加深极点 ansatz c_i = Σ_{k=1}^K c_{i,k}/(s-s0)^k,
   要求 c·S(s)·(s-s0)^R 不含禁区幂次。
   秩稳定 ⟹ 涌现的极点阶上界 K_a 和可允空间 V_a。
*)

Options[AdmissibleTailSpace] = {
    "Kmax" -> 10,         (* 最大搜索 K *)
    "JetOrder" -> 4,      (* S(s) jet 截断阶 *)
    "Tolerance" -> 10^(-8) (* 零空间数值容差 *)
};

AdmissibleTailSpace[A_, s_Symbol, s0_, opts:OptionsPattern[]] := Module[{
    Nn = Length[A], Kmax = OptionValue["Kmax"],
    jetOrder = OptionValue["JetOrder"], tol = OptionValue["Tolerance"],
    exponents, R, evals, Sjet, SjetList,
    isSpurious, K, prevDim, M, VK, dims = {},
    singType, evalsNNInt, classNote, classTag, jetNeed, vdim, freeIdx
},
    If[Nn == 0, Return[<|
        "K_a" -> 0, "AdmissibleSpace" -> {}, "Type" -> "empty",
        "Exponents" -> {}, "DimensionHistory" -> {}
    |>]];

    (* Step 1: 局部指数 *)
    {exponents, _} = LocalExponents[A, s, s0];
    If[exponents === {} || Length[exponents] == 0,
        (* A(s) 在 s0 处正则: 无约束 *)
        Return[<|
            "K_a" -> 0, "AdmissibleSpace" -> {{}},
            "Type" -> "regular", "Exponents" -> {},
            "DimensionHistory" -> {0}
        |>]
    ];

    (* Step 2: 留数矩阵分析 *)
    If[s0 === Infinity || s0 === \[Infinity],
        R = -Limit[s * A, s -> Infinity];
        If[!MatrixQ[R], R = Coefficient[A /. s -> 1/t, t, 1] (* t=1/s *)];
    ,
        R = Limit[(s - s0) * A, s -> s0];
    ];
    If[!MatrixQ[R] || Max[Abs[Flatten[R]]] == 0,
        Return[<|
            "K_a" -> 0, "AdmissibleSpace" -> {{}},
            "Type" -> "regular", "Exponents" -> exponents,
            "DimensionHistory" -> {0}
        |>]
    ];

    evals = Eigenvalues[R];

    (* 分类 (纲领 §2 逐点分类): 全部非负整数、无 log、单色群平凡 ⟹ spurious。
       log 检测: (i) R 不可对角化 (Jordan ⟹ log);
       (ii) 共振 (λ_i - λ_j ∈ ℤ) 使 Frobenius/Sylvester 递推在某阶不相容
       ⟹ FundamentalJet $Failed ⟹ log。
       2026-08-11 加入 (i)(ii): 此前只查非负整数, 把 bub10 d=6 s=1
       (λ={1,0} 共振物理阈值) 误判为 spurious。 *)
    evalsNNInt = Quiet[Module[{nev = N[evals]},
        VectorQ[nev, NumericQ] && AllTrue[nev,
            Im[#] == 0. && # >= -10.^(-9) &&
            Abs[Round[Re[#]] - Re[#]] < 10.^(-9) &]
    ]];

    isSpurious = False; SjetList = {}; classNote = "";
    If[evalsNNInt,
        If[MatrixRank[Eigenvectors[R]] < Nn,
            classNote = "Jordan block in R → log terms";
        ,
            (* Step 3: Fundamental Jet (需要到 Kmax 阶以供消去矩阵) *)
            jetNeed = Max[jetOrder, Kmax];
            Sjet = FundamentalJet[A, s, s0, jetNeed];
            If[Sjet === $Failed,
                classNote = "resonant Sylvester obstruction → log terms";
            ,
                isSpurious = True;
                If[Head[Sjet] === SeriesData,
                    (* N=1: 转换为系数列表 *)
                    SjetList = Table[{{SeriesCoefficient[Sjet, j]}}, {j, 0, jetNeed}];
                ,
                    If[ListQ[Sjet],
                        SjetList = Sjet;
                    ,
                        (* N=1 常数 jet: Series 对常数会褪去 SeriesData
                           (2026-08-11, 修复 A=1/s 情形约束全空) *)
                        SjetList = Join[{{{Sjet}}}, Table[{{0}}, {jetNeed}]];
                    ];
                ];
            ];
        ];
    ];

    (* Step 4: 逐阶加深 *)
    K = 0; prevDim = -1;
    classTag = If[classNote =!= "", " : " <> classNote, ""];
    Print["[Step 3] s = ", s0,
        " (", If[isSpurious, "spurious", "physical" <> classTag], ")"];
    Print["  exponents: ", N[evals]];

    While[K < Kmax,
        K++;
        vdim = Nn * K;

        (* 构建消去矩阵 *)
        {M, freeIdx} = BuildTailConstraints[Nn, K, SjetList, R, evals, isSpurious];

        If[Length[M] == 0 || MatrixRank[M, Tolerance -> 10.^(-8)] == 0,
            (* 无约束 — 自由度为全空间 *)
            AppendTo[dims, vdim];
            If[prevDim == vdim,
                Print["  K_a = ", K-1, ", dim(V_a) = ", vdim];
                Return[<|
                    "K_a" -> K-1, "AdmissibleSpace" -> IdentityMatrix[vdim],
                    "Type" -> If[isSpurious, "spurious-unconstrained", "physical"],
                    "Exponents" -> exponents,
                    "DimensionHistory" -> dims,
                    "Stabilized" -> True
                |>]
            ];
            prevDim = vdim;
            Continue[];
        ];

        (* 零空间 *)
        VK = NullSpace[M, Tolerance -> tol];
        AppendTo[dims, Length[VK]];

        If[Length[VK] == 0,
            (* 空零空间: 该奇点无允许 Laurent 尾 → 从候选集剪除 *)
            Print["  V_a = {0} at K = ", K, " → removing s0"];
            Return[<|
                "K_a" -> 0, "AdmissibleSpace" -> {{}},
                "Type" -> "removed",
                "Exponents" -> exponents,
                "DimensionHistory" -> dims,
                "Stabilized" -> True
            |>]
        ];

        If[Length[VK] == prevDim,
            (* 维数稳定 → 涌现的 K_a *)
            Print["  K_a = ", K-1, ", dim(V_a) = ", Length[VK]];
            Return[<|
                "K_a" -> K-1,
                "AdmissibleSpace" -> VK,
                "Type" -> If[isSpurious, "spurious", "physical"],
                "Exponents" -> exponents,
                "DimensionHistory" -> dims,
                "Stabilized" -> True
            |>]
        ];

        prevDim = Length[VK];
    ];

    Print["  not stabilized up to Kmax = ", Kmax, " → K_a = ∞"];
    <|
        "K_a" -> Infinity,
        "AdmissibleSpace" -> "Full",
        "Type" -> If[isSpurious, "spurious-unbounded", "physical"],
        "Exponents" -> exponents,
        "DimensionHistory" -> dims,
        "Stabilized" -> False
    |>
];

(* ============================================================ *)
(* 第 5 步: 无穷远指数界                                            *)
(* ============================================================ *)

InfinityDegreeBound[A_, s_Symbol] := Module[{
    Nn, infinityExponents
},
    Nn = Length[A];
    If[Nn == 0, Return[0]];

    {infinityExponents, _} = LocalExponents[A, s, Infinity];
    If[infinityExponents === {} || Length[infinityExponents] == 0,
        Return[0]
    ];

    (* 非 Fuchsian/非正规 ∞: 留数矩阵含 Indeterminate 等, 无法给出界。
       返回 Infinity (诚实无界), 避免未求值表达式污染参数计数 (2026-08-11)。 *)
    If[!VectorQ[N[infinityExponents], NumericQ],
        Print["[Step 5] warning: ∞ 处指数不可用 (非 Fuchsian/irregular) : d∞ 无界"];
        Return[Infinity]
    ];

    (* 多项式次数上界 = max(0, max_i ⌊-Re(λ_i)⌋) *)
    Max[0, Max[Floor[-Re /@ infinityExponents]]]
];

(* ============================================================ *)
(* 第 6 步: 完整 Bootstrap — 组装拟设                                *)
(* ============================================================ *)

BootstrapAnsatz[A_, s_Symbol, opts:OptionsPattern[]] := Module[{
    Nn = Length[A], singSet, singAnalysis, dInf, pole, expo,
    tailResult, activeSingularities = {}, totalParams = 0,
    tailOpts = FilterRules[{opts}, Options[AdmissibleTailSpace]]
},
    If[Nn == 0, Return[<|"Error" -> "Empty matrix"|>]];

    (* 第 1 步: 候选极点集 *)
    {singSet, _} = CandidateSingularities[A, s];
    Print["[Step 1] Candidate singularities: ", singSet];

    (* 第 2-3 步: 逐点分析 — 局部指数 + AdmissibleTailSpace *)
    singAnalysis = <||>;
    Do[
        {expo, _} = LocalExponents[A, s, pole];
        Print["[Step 2] s = ", pole, " → exponents: ", N[expo]];

        tailResult = AdmissibleTailSpace[A, s, pole, tailOpts];
        singAnalysis[pole] = <|
            "Exponents" -> expo,
            "AdmissibleTail" -> tailResult
        |>;

        (* 保留非 removed 的奇点 *)
        If[tailResult["Type"] =!= "removed",
            AppendTo[activeSingularities, pole];
            Print["  K_a = ", tailResult["K_a"],
              ", dim(V_a) = ", If[!tailResult["Stabilized"], "∞",
                If[MatrixQ[tailResult["AdmissibleSpace"]],
                  Length[tailResult["AdmissibleSpace"]], "full"]]];
        ,
            Print["  → removed (spurious)"];
        ];
    , {pole, singSet}];

    (* 第 5 步: 无穷远 *)
    dInf = InfinityDegreeBound[A, s];
    Print["[Step 5] d∞ = ", dInf];
    totalParams += Nn * (dInf + 1);

    (* 第 6 步: 参数计数 *)
    totalParams = Nn * (dInf + 1);  (* polynomial part *)
    Do[
        tailResult = singAnalysis[pole]["AdmissibleTail"];
        If[AssociationQ[tailResult] && tailResult["Stabilized"] &&
           tailResult["K_a"] < Infinity,
            If[MatrixQ[tailResult["AdmissibleSpace"]],
                totalParams += Length[tailResult["AdmissibleSpace"]],
                totalParams += 0  (* "Full" = unbounded *)
            ];
        ];
    , {pole, activeSingularities}];

    Print["[Step 6] Total free parameters: ",
      If[MemberQ[singAnalysis, "Full", Infinity], "∞", totalParams]];

    <|
        "Matrix" -> A,
        "Variable" -> s,
        "Dimension" -> Nn,
        "Singularities" -> activeSingularities,
        "SingularityAnalysis" -> singAnalysis,
        "InfinityDegree" -> dInf,
        "FreeParameters" -> totalParams
    |>
];

(* ============================================================ *)
(* 辅助: 易读显示                                                  *)
(* ============================================================ *)

BootstrapSummary::usage = "BootstrapSummary[ansatz] 打印 Bootstrap 结果摘要。";

BootstrapSummary[ansatz_Association] := Module[{
    sn = ansatz["Singularities"],
    sa = ansatz["SingularityAnalysis"],
    dInf = ansatz["InfinityDegree"],
    free = ansatz["FreeParameters"],
    Nn = ansatz["Dimension"],
    pole, tail
},
    Print["========================================"];
    Print["Bootstrap Reduction Ansatz Summary"];
    Print["========================================"];
    Print["Dimension: ", Nn];
    Print["Variable: ", ansatz["Variable"]];
    Print["\nStep 1 — Candidate singularities: ", sn];
    If[sn === {},
        Print["  (none — coefficient is polynomial in s)"]
    ];
    Print["\nStep 2-3 — Per-singularity analysis:"];
    Do[
        tail = sa[pole]["AdmissibleTail"];
        If[!AssociationQ[tail],
            Print["  s = ", pole, ": exponents = ", sa[pole]["Exponents"]];
            Continue[]];
        Print["  s = ", pole, " (", tail["Type"], ")"];
        Print["    exponents = ", N[tail["Exponents"]]];
        Print["    K_a = ", tail["K_a"]];
        Print["    stabilized = ", tail["Stabilized"]];
        If[MatrixQ[tail["AdmissibleSpace"]],
            Print["    dim(V_a) = ", Length[tail["AdmissibleSpace"]]];
            Print["    V_a basis (first row): ", Take[tail["AdmissibleSpace"][[1]], Min[5, Length[tail["AdmissibleSpace"][[1]]]]]];
        ];
    , {pole, sn}];

    Print["\nStep 5 — Infinity bound: d∞ = ", dInf];
    Print["\nStep 6 — Free parameters: ", free];

    Print["\nAnsatz form: c_i(s) = Σ_{pole} Σ_{k=1}^{K_pole}
      c_{i,pole,k}/(s-pole)^k + Σ_{m=0}^{d∞} p_{i,m} s^m"];
    Print["========================================"];
];

(* ============================================================ *)
(* TailSpaceAtOrder — V_a^(m): tail space with target singularity *)
(* order <= m (V-filtration level).  m = allowed integer pole     *)
(* order of c.J at s0; m = 0 is the original V_a (target analytic); *)
(* m grows -> drop the ell <= m rows of the jet-elimination matrix. *)
(* 2026-08-11: for spurious points only (W analytic).             *)
(* ============================================================ *)
Options[TailSpaceAtOrder] = {"Kmax" -> 10, "JetOrder" -> 4, "Tolerance" -> 10^(-8)};

TailSpaceAtOrder[A_, s_, s0_, m_, opts:OptionsPattern[]] := Module[{
    Nn = Length[A], Kmax = OptionValue["Kmax"], jetOrder = OptionValue["JetOrder"],
    tol = OptionValue["Tolerance"], R, evals, Sjet, SjetList, rows, V, isSpurious,
    evalsNNInt, jetNeed, nRows, keep, ellOf, K, jj, M
  },
    If[Nn == 0, Return[<|"m" -> m, "dim" -> 0, "Type" -> "empty"|>]];
    R = Limit[(s - s0) * A, s -> s0];
    If[!MatrixQ[R] || Max[Abs[Flatten[R]]] == 0,
        Return[<|"m" -> m, "dim" -> 0, "Type" -> "regular"|>]
    ];
    evals = Eigenvalues[R];
    evalsNNInt = Quiet[Module[{nev = N[evals]},
        VectorQ[nev, NumericQ] && AllTrue[nev,
            Im[#] == 0. && # >= -10.^(-9) &&
            Abs[Round[Re[#]] - Re[#]] < 10.^(-9) &]
    ]];

    isSpurious = False; SjetList = {};
    If[evalsNNInt,
        If[MatrixRank[Eigenvectors[R]] < Nn,
            (* Jordan -> log -> physical *)
            Null
        ,
            jetNeed = Max[jetOrder, Kmax];
            Sjet = FundamentalJet[A, s, s0, jetNeed];
            If[Sjet === $Failed,
                Null
            ,
                isSpurious = True;
                If[Head[Sjet] === SeriesData,
                    SjetList = Table[{{SeriesCoefficient[Sjet, j]}}, {j, 0, jetNeed}];
                ,
                    If[ListQ[Sjet],
                        SjetList = Sjet;
                    ,
                        SjetList = Join[{{{Sjet}}}, Table[{{0}}, {jetNeed}]];
                    ];
                ];
            ];
        ];
    ];

    If[!isSpurious,
        Return[<|"m" -> m, "dim" -> Null, "Type" -> "physical",
            "Note" -> "W not analytic at s0; V-filtration needs the real branch structure"|>]
    ];

    (* full jet-elimination matrix, rows ordered by (ell, j) *)
    {rows, _} = BuildTailConstraints[Nn, Kmax, SjetList, R, evals, isSpurious];
    nRows = Length[rows];
    (* keep only rows with ell > m *)
    keep = Select[Range[nRows], Ceiling[#/Nn] > m &];
    If[keep === {},
        Return[<|"m" -> m, "dim" -> Nn * Kmax, "Type" -> "spurious-unconstrained"|>]
    ];
    V = NullSpace[rows[[keep]], Tolerance -> tol];
    <|"m" -> m, "dim" -> Length[V], "Type" -> "spurious", "N" -> Nn, "Kmax" -> Kmax|>
];

End[]  (* `Private` *)
EndPackage[]
