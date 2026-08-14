(* ::Package:: *)
(* MatchingEngine.wl — B4R-Dimension 轨道 B: matching 引擎 (B1-B3)         *)
(*                                                                       *)
(* B1: Laurent 数据库 schema                                             *)
(* B2: 约化系数 ansatz 构造器 (§3)                                        *)
(* B3: §4.1 阶数匹配 (免费约束)                                           *)
(*                                                                       *)
(* 约定:                                                                 *)
(* - 维数 Laurent 展开用 ε: d = d* - 2ε                                   *)
(*   (mEvaluate[..., ν*-ε, ...] 的 ε 即此; d-d* = -2ε)                    *)
(* - 主积分 Laurent 数据是外部输入 (修正纲领 §2.2)                         *)

BeginPackage["B4R`MatchingEngine`"]

(* ===== B1: Laurent 数据库 schema =====
  LaurentDB = <|
    "Topology" -> "VC111",
    "Kinematics" -> {m1->1, ...},
    "Masters" -> {j[...], ...},               (* 主积分列表 *)
    "ExceptionalPoints" -> <|
        d* -> <|                              (* d* 为整数或有理数 *)
            j[...] -> <|
                "Order"  -> n,                (* 极点阶数 (正整数; 0=正则) *)
                "Coeffs" -> {c_{-n}, c_{-n+1}, ..., c_K}  (* ε 幂次升序 *)
            |>, ... |>, ... |>,
    "RegularPoints" -> <| d0 -> {M1(d0), M2(d0), ...} |>,
    "Convention" -> "d = d* - 2 eps",
    "Source" -> ... |>
*)

NewLaurentDB::usage =
    "NewLaurentDB[top, kin, masters] 创建空 Laurent 数据库 (B1 schema)。";

LaurentDBAddPole::usage =
    "LaurentDBAddPole[db, dstar, master, order, coeffs] 写入例外点 Laurent 数据 \
(coeffs 为 ε 幂次升序列表, 从 ε^{-order} 开始)。";

LaurentDBAddPoint::usage =
    "LaurentDBAddPoint[db, d0, values] 写入非例外点的值 (masters 顺序)。";

LaurentDBPoleOrder::usage =
    "LaurentDBPoleOrder[db, dstar, master] 查询主积分在 d* 的极点阶数 (无数据返回 0)。";

(* ===== B2: ansatz 构造器 (修正纲领 §3) ===== *)

BootstrapAnsatzD::usage =
    "BootstrapAnsatzD[poles, orderBounds, polyDegs, opts] 构造约化系数 ansatz。
  poles:       候选极点集 {d1, d2, ...}
  orderBounds: <|d1->m1, ...|> 或单一整数 (各极点阶数界)
  polyDegs:    各主积分的多项式次数界 {D1, D2, ...} 或单一整数
  nMasters:    选项, 主积分个数 (polyDegs 为列表时可省)
返回 <|\"Ansatz\" -> {c_1[d], ...}, \"Params\" -> {r[...],..., a[...],...},
        \"ParamRules\" -> 参数结构说明 |>。
ansatz: c_i(d) = Σ_{d*} Σ_{k=1}^{m_{d*}} r[i,d*,k]/(d-d*)^k + Σ_j a[i,j] d^j";

(* ===== B3: §4.1 阶数匹配 ===== *)

OrderMatchConstraints::usage =
    "OrderMatchConstraints[ans, targetPoleOrders, masterPoleOrders] 产生阶数匹配的 \
齐次约束 (参数 -> 0 规则列表)。
  ans:              BootstrapAnsatzD 的输出
  targetPoleOrders: <|d* -> N_J|> 目标 J 在各 d* 的极点阶数 (正则 = 0 或负)
  masterPoleOrders: <|d* -> {n_1, n_2, ...}|> 各主积分在 d* 的极点阶数
约束逻辑 (§4.1): c_i 在 d* 的极点阶数不得超过 N_J(d*) - n_i(d*);
超出的留数参数必须为零。";

(* ===== B4: §4.2 Laurent 系数匹配 ===== *)

LaurentMatchConstraints::usage =
    "LaurentMatchConstraints[ans, db, dstar, targetPoleOrder] 产生 Laurent 系数匹配的 \
齐次线性方程 (§4.2)。使用 db 中各主积分在 dstar 的 Laurent 数据, 提取 RHS = Σ c_i·M_i \
在 d* 处 (d-d*)^k 的系数, 对所有低于目标极点阶数的层给出 coefficient == 0。
  ans:             BootstrapAnsatzD 的输出 (ansatz 数 = 主积分数)
  db:              B1 Laurent 数据库 (d = d* - 2 eps 约定)
  dstar:           例外维数
  targetPoleOrder: N_J (目标在 d* 的极点阶数; 正则 = 0)
返回 {eq1, eq2, ...} (lhs == 0 形式)。
注: ansatz 中未覆盖的更高阶项被自动忽略 — 调用者须保证 ansatz 阶数界与
B3 的 kill 规则相容 (建议先 ApplyOrderMatchKills)。";

(* ===== B5: 系统组装 (纲领 §5 输出) ===== *)

Options[AssembleConstraintSystem] = {"Precision" -> 50};

AssembleConstraintSystem::usage =
    "AssembleConstraintSystem[ans, constraints] 组装齐次约束系统 A·p = 0 并刻画解空间 — \
这是纲领的直接产出 (约束, 而非完全确定的约化系数)。
  constraints: 方程列表 (lhs == 0) 或 lhs 列表
返回 <|\"Matrix\", \"Rank\", \"Nullity\", \"FreeParams\", \"ConstrainedParams\", \"NullSpace\"|>。
Nullity = 剩余自由度 = 仅靠主积分数据无法确定、需要目标额外信息的参数维数。";

EvaluationEquation::usage =
    "EvaluationEquation[ans, db, d0, jValue] 产生 §4.3 的非齐次求值方程 \
Σ c_i(d0; params)·M_i(d0) == jValue (M_i 取自 db 正则点, jValue 为目标数值输入)。";

ApplyOrderMatchKills::usage =
    "ApplyOrderMatchKills[ans, b3result] 将 B3 的 kill 规则应用到 ansatz, \
返回收缩后的 ans (Ansatz/Params 已更新)。";

Begin["`Private`"]

(* ---------- B1 ---------- *)

NewLaurentDB[top_String, kin_List, masters_List] := <|
    "Topology" -> top,
    "Kinematics" -> kin,
    "Masters" -> masters,
    "ExceptionalPoints" -> <||>,
    "RegularPoints" -> <||>,
    "Convention" -> "d = d* - 2 eps",
    "Timestamp" -> DateString[]
|>;

LaurentDBAddPole[db_Association, dstar_, master_, order_Integer, coeffs_List] := Module[
    {eps = db["ExceptionalPoints"], entry},
    If[! KeyExistsQ[eps, dstar], eps[dstar] = <||>];
    eps[dstar] = Append[eps[dstar], master -> <|"Order" -> order, "Coeffs" -> coeffs|>];
    Append[db, "ExceptionalPoints" -> eps]
];

LaurentDBAddPoint[db_Association, d0_, values_List] :=
    Append[db, "RegularPoints" -> Append[db["RegularPoints"], d0 -> values]];

LaurentDBPoleOrder[db_Association, dstar_, master_] :=
    If[KeyExistsQ[db["ExceptionalPoints"], dstar] &&
       KeyExistsQ[db["ExceptionalPoints"][dstar], master],
        db["ExceptionalPoints"][dstar][master]["Order"],
        0
    ];

(* ---------- B2 ---------- *)

Options[BootstrapAnsatzD] = {"SymbolR" -> r, "SymbolA" -> a};

BootstrapAnsatzD[poles_List, orderBounds_, polyDegs_, opts : OptionsPattern[]] := Module[
    {ob, pd, nM, rSym, aSym, ansatz, params},
    ob = If[AssociationQ[orderBounds], orderBounds,
        AssociationThread[poles, ConstantArray[orderBounds, Length[poles]]]];
    nM = If[ListQ[polyDegs], Length[polyDegs], 1];
    pd = If[ListQ[polyDegs], polyDegs, ConstantArray[polyDegs, nM]];
    {rSym, aSym} = {OptionValue["SymbolR"], OptionValue["SymbolA"]};
    ansatz = Table[
        Sum[rSym[i, ds, k]/(d - ds)^k, {ds, poles}, {k, ob[ds]}]
        + Sum[aSym[i, jj] d^jj, {jj, 0, pd[[i]]}],
        {i, nM}];
    params = Flatten[{
        Table[rSym[i, ds, k], {i, nM}, {ds, poles}, {k, ob[ds]}],
        Table[aSym[i, jj], {i, nM}, {jj, 0, pd[[i]]}]
    }];
    <|
        "Ansatz" -> ansatz,
        "Params" -> params,
        "Poles" -> poles,
        "OrderBounds" -> ob,
        "PolyDegrees" -> pd,
        "DimSymbol" -> d,
        "SymbolR" -> rSym,
        "SymbolA" -> aSym
    |>
];

(* ---------- B3 ---------- *)

(* §4.1 严格语义 (修正文档 §9 的不一致):
   对每个 d*, 逐层向下扫描: 当前可及的最高极点层 mmax = max_i(bound_i + n_i)。
   - 若 mmax <= N_J: 该 d* 无更多约束。
   - 若某层只有一个贡献主积分: 其顶阶留数参数必须为零 (kill), 该 master 的
     有效阶数界降 1, 继续扫描下一层。
   - 若某层有多个贡献者: 发出合并方程 Σ a_lead^{(i)}·r_i = 0 (alead 为主积分
     首项 Laurent 系数, 符号占位) 并停止 —— 更深层属于 §4.2 (B4) 的范畴。
   若贡献者的阶数界已降到 0 而 n_i 超过 N_J: c_i 在 d* 处本身必须为零 (正则匹配),
   同样以合并方程形式发出。 *)
OrderMatchConstraints[ans_Association, targetPoleOrders_Association,
    masterPoleOrders_Association] := Module[
    {poles, ob, nM, rSym, kills = {}, eqs = {}, ds, nJ, bounds,
     levels, mmax, contrib, i0, iter},
    poles = ans["Poles"];
    ob = ans["OrderBounds"];
    nM = Length[ans["Ansatz"]];
    rSym = ans["SymbolR"];
    Do[
        If[! KeyExistsQ[targetPoleOrders, ds] || ! KeyExistsQ[masterPoleOrders, ds],
            Continue[]];
        nJ = targetPoleOrders[ds];
        bounds = Table[ob[ds], {nM}];
        For[iter = 0, iter < Total[Table[ob[ds], {nM}]] + 1, iter++,
            levels = Table[bounds[[i]] + masterPoleOrders[ds][[i]], {i, nM}];
            mmax = Max[levels];
            If[mmax <= nJ, Break[]];
            contrib = Flatten[Position[levels, mmax]];
            If[Length[contrib] == 1 && bounds[[contrib[[1]]]] > 0,
                (* 唯一贡献者且尚有留数可杀 *)
                i0 = contrib[[1]];
                AppendTo[kills, rSym[i0, ds, bounds[[i0]]] -> 0];
                bounds[[i0]] = bounds[[i0]] - 1,
                (* 多贡献者, 或唯一贡献者留数已杀尽:
                   发合并方程 Σ alead_i·(顶阶留数 或 c_i 在 d* 的正则值) = 0 *)
                AppendTo[eqs,
                    Sum[If[bounds[[i]] > 0,
                            alead[ds, i] * rSym[i, ds, bounds[[i]]],
                            alead[ds, i] * ((ans["Ansatz"][[i]] /. kills) /. ans["DimSymbol"] -> ds)],
                        {i, contrib}] == 0];
                Break[]
            ]
        ],
        {ds, poles}];
    <|"Kills" -> kills, "Equations" -> eqs|>
];

(* ---------- B4 ---------- *)

ApplyOrderMatchKills[ans_Association, b3result_Association] := Module[
    {kills = b3result["Kills"], newAns, newParams},
    newAns = ans["Ansatz"] /. kills;
    newParams = DeleteCases[ans["Params"] /. kills, 0];
    Append[ans, {"Ansatz" -> newAns, "Params" -> newParams}]
];

LaurentMatchConstraints[ans_Association, db_Association, dstar_,
    targetPoleOrder_Integer] := Module[
    {dS = ans["DimSymbol"], eps, masters, ep, total, i, mi, entry,
     ord, coeffs, mSer, cSer, k, lo, eqs = {}, cOf},
    masters = db["Masters"];
    If[! KeyExistsQ[db["ExceptionalPoints"], dstar], Return[{}]];
    ep = db["ExceptionalPoints"][dstar];
    (* RHS = Σ_i c_i(d)·M_i(d), d = dstar - 2 eps *)
    total = 0;
    Do[
        mi = masters[[i]];
        If[! KeyExistsQ[ep, mi], Continue[]];
        entry = ep[mi];
        ord = entry["Order"];
        coeffs = entry["Coeffs"];
        (* M_i 的 SeriesData (ε 约定) *)
        mSer = SeriesData[eps, 0, coeffs, -ord, -ord + Length[coeffs], 1];
        (* c_i ansatz 在 d = dstar - 2 eps 的级数; 展开的 ε 阶数上限取
           (可用 M_i 数据长度 + ansatz 极点后多项式阶) 的保守值 *)
        cSer = Series[ans["Ansatz"][[i]] /. dS -> dstar - 2*eps,
            {eps, 0, ans["PolyDegrees"][[i]] + 2}];
        total = total + cSer * mSer;
    , {i, Length[masters]}];
    If[total === 0, Return[{}]];
    (* 低于目标极点阶数的所有层必须为零 *)
    lo = If[Head[total] === SeriesData, total[[4]], 0];
    Do[
        cOf = SeriesCoefficient[total, k];
        If[cOf =!= 0, AppendTo[eqs, cOf == 0]];
    , {k, lo, -targetPoleOrder - 1}];
    eqs
];

(* ---------- B5 ---------- *)

AssembleConstraintSystem[ans_Association, constraints_List, opts : OptionsPattern[]] := Module[
    {vars, lhs, matA, prec, matN, rank, nsv, rref, pivotCols, freeIdx, tol},
    prec = OptionValue["Precision"];
    tol = 10^(-(prec - 15));
    vars = ans["Params"];
    lhs = constraints /. Equal -> Subtract;
    If[lhs === {}, Return[<|"Matrix" -> {}, "Rank" -> 0, "Nullity" -> Length[vars],
        "FreeParams" -> vars, "ConstrainedParams" -> {}|>]];
    matA = Normal[Last[CoefficientArrays[lhs, vars]]];
    matN = N[matA, prec];
    rank = MatrixRank[matN, Tolerance -> tol];
    nsv = NullSpace[matN, Tolerance -> tol];
    (* pivot 列 = 被约束的参数组合; 非 pivot 列 = 完全自由参数 *)
    rref = RowReduce[matN, Tolerance -> tol];
    pivotCols = Flatten[Position[First[#], 1] & /@
        Select[rref, AnyTrue[#, Abs[#] > tol &] &]];
    pivotCols = Flatten[Table[
        With[{row = rref[[r]]},
            If[AnyTrue[row, Abs[#] > tol &],
                FirstPosition[row, _?(Abs[#] > tol &)][[1]], Nothing]],
        {r, Length[rref]}]];
    freeIdx = Complement[Range[Length[vars]], pivotCols];
    <|
        "Matrix" -> matA,
        "Rank" -> rank,
        "Nullity" -> Length[vars] - rank,
        "NumParams" -> Length[vars],
        "FreeParams" -> vars[[freeIdx]],
        "ConstrainedParams" -> vars[[pivotCols]],
        "NullSpace" -> nsv
    |>
];

EvaluationEquation[ans_Association, db_Association, d0_, jValue_] := Module[
    {dS = ans["DimSymbol"], mvals},
    If[! KeyExistsQ[db["RegularPoints"], d0],
        Return[$Failed]];
    mvals = db["RegularPoints"][d0];
    (* J(d0) = Σ c_i(d0; params) M_i(d0) *)
    (ans["Ansatz"] /. dS -> d0) . mvals == jValue
];

End[]

EndPackage[]
