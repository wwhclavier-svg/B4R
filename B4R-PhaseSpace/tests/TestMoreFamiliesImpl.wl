(* TestMoreFamiliesImpl.wl — 实现部分, 由 TestMoreFamilies.wl (包装) 通过 Get 加载 *)
(* 前置: FIDev + BootstrapPhaseSpace 已加载, Global` 遮蔽符号已清除, $FamSel 已设置 *)

(* ============================================================ *)
(* SymbolicReduce — 从 ValidateBubEqual.wl 复制 (符号 IBP 约化)      *)
(* ============================================================ *)
SymbolicReduce[ibpEqs_List, targets_List, masters_List] := Module[{
    allInts, nonMasters, ntotal, nn, nm,
    mat, rhs, rref, nr, pivots, pivotsDesc,
    exprMap, pivotCol, k, expr, subExpr
},
    nonMasters = Complement[Union[Cases[ibpEqs, "j"[___], Infinity], targets], masters];
    allInts = Join[nonMasters, masters];
    nn = Length[nonMasters]; nm = Length[masters]; ntotal = nn + nm;
    If[nn == 0, Return[Table[t -> t, {t, targets}]]];
    {rhs, mat} = CoefficientArrays[ibpEqs, allInts];
    If[mat === 0, Return[Table[t -> 0, {t, targets}]]];
    rref = RowReduce[Join[mat, Transpose[{rhs}], 2]];
    rref = DeleteCases[rref, row_ /; AllTrue[row, # === 0 &]];
    nr = Length[rref];
    pivots = {};
    Do[
        pivotCol = 1;
        While[pivotCol <= ntotal && rref[[ri, pivotCol]] === 0, pivotCol++];
        If[pivotCol <= ntotal, AppendTo[pivots, {pivotCol, ri}]], {ri, nr}];
    exprMap = Association[];
    Do[exprMap[allInts[[nn + i]]] = masters[[i]], {i, nm}];
    Do[If[!KeyExistsQ[exprMap, nonMasters[[i]]], exprMap[nonMasters[[i]]] = nonMasters[[i]]], {i, nn}];
    pivotsDesc = Reverse[SortBy[pivots, First]];
    Do[
        {pivotCol, ri} = pivotsDesc[[idx]];
        expr = -rref[[ri, ntotal + 1]];
        Do[If[rref[[ri, k]] =!= 0,
            subExpr = exprMap[allInts[[k]]];
            If[subExpr =!= 0, expr = expr - rref[[ri, k]] * subExpr]
        ], {k, pivotCol + 1, ntotal}];
        exprMap[allInts[[pivotCol]]] = Together[expr],
        {idx, Length[pivotsDesc]}];
    Table[If[KeyExistsQ[exprMap, targets[[i]]],
        targets[[i]] -> Together[exprMap[targets[[i]]]], Nothing], {i, Length[targets]}]
];

(* IBP 方程列表展开守卫 (与 GenerateDE 内部一致) *)
UnwrapIBP[ibpEqs_] := Module[{e = ibpEqs, iter = 0},
    If[Head[e] =!= List, e = {e}];
    While[Length[e] == 1 && !MatchQ[Head[e[[1]]], Plus | Times | Equal] && iter < 5,
        e = e[[1]]; If[Head[e] =!= List, e = {e}]; iter++];
    e
];

(* 有理函数极点+阶: 返回 {{root, order}, ...} *)
PoleList[rat_, var_Symbol] := Module[{den, fl, out = {}},
    den = Denominator[Together[rat]];
    If[FreeQ[den, var], Return[{}]];
    fl = FactorList[den];
    Do[
        If[FreeQ[f[[1]], var], Continue[]];
        Do[AppendTo[out, {r, f[[2]]}],
            {r, var /. Solve[f[[1]] == 0, var]}];
    , {f, fl}];
    out
];

(* 非负整数判定 (精确) *)
NonNegIntQ[x_] := IntegerQ[x] && x >= 0;

(* ============================================================ *)
(* 真物理导数 d/ds = p·∂_p/(2s) (单外腿 1-loop)                    *)
(*                                                              *)
(* FIDev DifferentiateIntegral 的朴素公式 ∂j[ν]/∂s = -Σ ν_a(∂D_a/∂s)j[ν+e_a] *)
(* 把 k·p 当作与 s 无关 —— 不是物理 d/ds (2026-08-10 证明):        *)
(*   反例 bub00: j[1,1] ∝ s^{d/2-2} ⟹ 真 j' = (d-4)/(2s) j,      *)
(*   朴素公式给出 -j[1,2] = (d-3)/s j。                           *)
(* 链式法则 (p·∂_p/(2s), 1-loop 单外腿):                           *)
(*   2p·(k-p) = (m1²-m2²) - s + D1 - D2                          *)
(*   ⟹ j[ν1,ν2]' = (ν2/(2s)) [ j[ν1-1,ν2+1] - j[ν] + (m1²-m2²-s) j[ν1,ν2+1] ] *)
(* 数值验证 (dbg-trueder.wl, 2026-08-11 修正其 j12 缺 (-1)^3 负号后):                    *)
(*   bub11 d=4-2ε, s=2: 该公式 RHS 与有限差分 dj/ds 精确一致,     *)
(*   朴素公式明显不符。                                           *)
(* ============================================================ *)
TrueDerBubble[integral_, var_, m1sq_, m2sq_] := Module[{f, idx},
    f = integral[[1]]; idx = Rest[List @@ integral];
    Expand[idx[[2]]/(2 var) (
        "j"[f, Sequence @@ (idx + {-1, 1})] -
        "j"[f, Sequence @@ idx] +
        (m1sq - m2sq - var) "j"[f, Sequence @@ (idx + {0, 1})]
    )]
];

(* Tri (无质量, 变量 s1=p1²): 只有 D2=(k1-p1)² 含 p1 *)
TrueDerTri[integral_, var_] := Module[{f, idx},
    f = integral[[1]]; idx = Rest[List @@ integral];
    Expand[idx[[2]]/(2 var) (
        "j"[f, Sequence @@ (idx + {-1, 1, 0})] -
        "j"[f, Sequence @@ idx] -
        var "j"[f, Sequence @@ (idx + {0, 1, 0})]
    )]
];

(* ============================================================ *)
(* AnalyzeFamily — 单族完整流水线                                  *)
(* ============================================================ *)
AnalyzeFamily[fam_String, top_, var_Symbol, targetsAll_List, dVals_List,
    depth_Integer:3, basisCfg_:None, ibpRules_:{}, derivMode_String:"naive",
    masses_List:{}, landau_List:{}] := Module[{
    pd, sprule, lm, em, sector, seeds, ibp, allF, mastersAll, masters2,
    derivAll, depQ, basis, pending, assembled, m, dv, sh, rr, expr, newMs,
    A, ii, jj, leftover, symbolicOK = True, famFailed = False,
    candSym, famName
},
    Print["\n########## FAMILY: ", fam, " ##########"];
    pd = PDList[top]; sprule = SPRule[top]; lm = LoopMom[top]; em = ExtMom[top];
    sector = TopSector[top];
    Print["[setup] PD = ", pd];
    Print["[setup] SPRule = ", sprule];
    Print["[setup] variable = ", var, ", seeds depth r=", depth];

    (* ---- Step 0a: IBP 系统 ---- *)
    ibp = TimeConstrained[
        seeds = IBPSeeds[sector, depth, 0];
        GenerateIBPSeeds[top, seeds],
        300, $Aborted];
    If[ibp === $Aborted, Print["[FAIL] GenerateIBPSeeds timeout"]; Return[$Failed]];
    ibp = ZeroSectorFilter[ibp, pd, sprule, lm, em];
    ibp = TadpoleReduction[ibp, pd, lm, em];
    ibp = UnwrapIBP[ibp];
    If[ibpRules =!= {}, ibp = ibp /. ibpRules;
        Print["[ibp] symmetrization rules applied: ", ibpRules]];
    allF = LaportaSort@Union@Cases[ibp, "j"[___], Infinity];
    Print["[ibp] ", Length[ibp], " equations, ", Length[allF], " distinct integrals"];

    (* ---- Step 0b: masters (有限域计数 + canonical 基) ---- *)
    mastersAll = FindMasters[ibp, Reverse[allF]];
    masters2   = FindMasters[ibp, Reverse[allF]];
    If[Length[mastersAll] =!= Length[masters2],
        Print["[warn] FindMasters count unstable: ",
            Length[mastersAll], " vs ", Length[masters2]]];
    mastersAll = LaportaSort[mastersAll];
    Print["[masters] N_all = ", Length[mastersAll], ": ", mastersAll];

    (* 族名修正: ApplyRules 派生的匿名拓扑使 IBP 用 "Fam" 作为族名,
       将 targets/配置基重写到实际族名 *)
    If[Length[mastersAll] > 0,
        famName = mastersAll[[1, 1]];
        targetsAll = targetsAll /. "j"[_, ii__] :> "j"[famName, ii];
        If[ListQ[basisCfg], basisCfg = basisCfg /. "j"[_, ii__] :> "j"[famName, ii]];
    ];

    (* 导数算子: naive (FIDev 朴素公式, 非物理 d/ds) vs true (p·∂_p/(2s)) *)
    derFun = If[derivMode === "true",
        If[Length[Rest[List @@ mastersAll[[1]]]] === 3,
            TrueDerTri[#, var] &,
            TrueDerBubble[#, var, masses[[1]], masses[[2]]] &],
        DifferentiateIntegral[#, var, pd, sprule] &];
    Print["[de] derivative mode: ", derivMode];

    (* ---- Step 0c: 符号 DE ---- *)
    If[ListQ[basisCfg],
        (* 配置基: 直接以 basisCfg 为约化基组装 *)
        basis = basisCfg;
        If[Length[basis] =!= Length[mastersAll],
            Print["[warn] configured basis size ", Length[basis],
                " != N_all ", Length[mastersAll]]];
        derivAll = derFun /@ basis;
        If[MemberQ[derivAll, 0],
            Print["[warn] configured basis has s-independent element(s): ",
                Pick[basis, derivAll, 0]]];
        assembled = <||>;
        Do[
            sh = Union@Cases[derivAll[[ii]], "j"[___], Infinity];
            rr = TimeConstrained[SymbolicReduce[ibp, sh, basis], 300, $Aborted];
            If[rr === $Aborted,
                Print["[warn] SymbolicReduce timeout at basis element ", basis[[ii]],
                    " — FALLBACK to fixed d"];
                symbolicOK = False; Break[]];
            assembled[basis[[ii]]] = Expand[(derivAll[[ii]] /. rr) /. ibpRules];
        , {ii, Length[basis]}];
        If[!symbolicOK,
            ibp = ibp /. $d -> dVals[[-1]];
            Do[
                dv = derivAll[[ii]] /. $d -> dVals[[-1]];
                sh = Union@Cases[dv, "j"[___], Infinity];
                rr = SymbolicReduce[ibp, sh, basis];
                assembled[basis[[ii]]] = Expand[(dv /. rr) /. ibpRules];
            , {ii, Length[basis]}];
            Print["[de] FALLBACK: using fixed d = ", dVals[[-1]]];
        ];
        Print["[de] configured basis: ", basis];
    ,
        (* 自动闭包基 *)
        derivAll = derFun /@ mastersAll;
        depQ = (# =!= 0) & /@ derivAll;
        basis = LaportaSort@Pick[mastersAll, depQ];
        Print["[de] s-dependent masters: ", basis];
        Print["[de] constant masters (zero rows if in closure): ",
            Complement[mastersAll, basis]];

        assembled = <||>;
        pending = basis;
        Block[{iter = 0},
            While[pending =!= {} && iter < 20,
                iter++;
                m = First[pending]; pending = Rest[pending];
                dv = derFun[m];
                sh = Union@Cases[dv, "j"[___], Infinity];
                rr = TimeConstrained[SymbolicReduce[ibp, sh, mastersAll], 300, $Aborted];
                If[rr === $Aborted,
                    Print["[warn] SymbolicReduce timeout at master ", m,
                        " — FALLBACK to fixed d"];
                    symbolicOK = False; Break[]];
                expr = Expand[(dv /. rr) /. ibpRules];
                assembled[m] = expr;
                newMs = Intersection[Union@Cases[expr, "j"[___], Infinity], mastersAll];
                Do[If[!MemberQ[basis, nm] && !KeyExistsQ[assembled, nm],
                    AppendTo[basis, nm]; AppendTo[pending, nm]], {nm, newMs}];
                basis = LaportaSort[basis];
            ];
        ];
        If[!symbolicOK,
            (* fallback: 固定 d = dVals[[-1]] 重建 *)
            ibp = ibp /. $d -> dVals[[-1]];
            basis = LaportaSort@Pick[mastersAll, depQ];
            assembled = <||>; pending = basis;
            Block[{iter = 0},
                While[pending =!= {} && iter < 20,
                    iter++;
                    m = First[pending]; pending = Rest[pending];
                    dv = derFun[m] /. $d -> dVals[[-1]];
                    sh = Union@Cases[dv, "j"[___], Infinity];
                    rr = SymbolicReduce[ibp, sh, mastersAll];
                    expr = Expand[(dv /. rr) /. ibpRules];
                    assembled[m] = expr;
                    newMs = Intersection[Union@Cases[expr, "j"[___], Infinity], mastersAll];
                    Do[If[!MemberQ[basis, nm] && !KeyExistsQ[assembled, nm],
                        AppendTo[basis, nm]; AppendTo[pending, nm]], {nm, newMs}];
                    basis = LaportaSort[basis];
                ];
            ];
            Print["[de] FALLBACK: using fixed d = ", dVals[[-1]]];
        ];
        (* 自动基: 约化基是 mastersAll, 但 A 只覆盖 basis —
           交叉验证统一用 basis 作约化基更一致, 这里不重写 assembled *)
    ];

    (* ---- Step 0d: 组装 A ---- *)
    A = ConstantArray[0, {Length[basis], Length[basis]}];
    Do[
        expr = assembled[basis[[ii]]];
        Do[A[[ii, jj]] = Coefficient[expr, basis[[jj]]], {jj, Length[basis]}];
        leftover = Together[expr - A[[ii]] . basis];
        If[leftover =!= 0,
            Print["[warn] row ", ii, " closure leftover: ", leftover];
            famFailed = True];
    , {ii, Length[basis]}];
    A = Together[A];
    Print["[A] N = ", Length[basis], ", basis = ", basis];
    Print["[A] matrix (", If[symbolicOK, "symbolic $d", "d fixed"], "):"];
    Do[Print["   row ", ii, ": ", A[[ii]]], {ii, Length[A]}];

    (* 符号 d 的候选极点 (结构性参考) *)
    candSym = Quiet[CandidateSingularities[A, var][[1]]];
    Print["[A] candidate poles (symbolic): ", candSym];

    (* ---- 每个 d 值: bootstrap + 交叉验证 ---- *)
    Do[AnalyzeAtD[fam, A, basis, ibp, mastersAll, targetsAll, var, dVal, symbolicOK,
        landau],
        {dVal, dVals}];

    Print["########## END ", fam, " ##########"];
    $famOK = True;
];

(* ============================================================ *)
(* AnalyzeAtD — 固定 d 下的 bootstrap + IBP 交叉验证                 *)
(* ============================================================ *)
AnalyzeAtD[fam_, A_, basis_, ibp_, mastersAll_, targetsAll_, var_, dVal_,
    symbolicOK_, landau_List:{}] := Module[{
    Ad, cand, expo, isSpur, tail, dInf, spuriousInfo = <||>, totalFree,
    anyPhysical = False, ibpD, targets, redT, bs
},
    Print["\n===== [", fam, "] d = ", dVal, " ====="];
    Ad = If[symbolicOK, Together[A /. $d -> dVal], A];
    If[Length[Ad] == 0, Print["(empty A)"]; Return[]];
    Print["A(d=", dVal, "):"];
    Do[Print["   row ", i, ": ", Ad[[i]]], {i, Length[Ad]}];

    (* 候选极点 *)
    cand = Quiet[CandidateSingularities[Ad, var][[1]]];
    Print["candidate poles: ", N[cand]];

    (* 逐点局部分析 (分类判据由 AdmissibleTailSpace 给出:
       非负整数谱 + R 可对角化 + Frobenius 递推无共振障碍 ⟹ spurious) *)
    Do[
        {expo, _} = Quiet[LocalExponents[Ad, var, pole]];
        If[expo === {} || !VectorQ[N[expo], NumericQ],
            Print["  pole ", pole, ": exponents unavailable (", expo,
                ") — non-Fuchsian or irregular; no D-module bound"];
            spuriousInfo[pole] = <|"exponents" -> {}, "spurious" -> False,
                "failed" -> True|>;
            Continue[]];
        tail = TimeConstrained[
            Quiet[AdmissibleTailSpace[Ad, var, pole, "Kmax" -> 8]], 120, $Aborted];
        If[tail === $Aborted || !AssociationQ[tail],
            Print["  pole ", pole, ": tail analysis TIMEOUT/failed"];
            spuriousInfo[pole] = <|
                "exponents" -> Rationalize[N[expo], 10^-9],
                "spurious" -> False, "failed" -> True|>;
            Continue[]];
        spuriousInfo[pole] = <|
            "exponents" -> Rationalize[N[expo], 10^-9],
            "spurious" -> StringMatchQ[tail["Type"], "spurious" ~~ ___],
            "failed" -> False,
            "K_a" -> tail["K_a"],
            "dim" -> If[MatrixQ[tail["AdmissibleSpace"]],
                Length[tail["AdmissibleSpace"]], Infinity]|>;
        Print["  pole ", N[pole], ": λ=", spuriousInfo[pole]["exponents"],
            ", type=", tail["Type"], ", K_a=", tail["K_a"],
            ", dimHist=", tail["DimensionHistory"]];
        (* Landau 覆盖 (纲领 §1 "Landau + pole = Joint" 情形):
           D-module spurious 但该点是族的 Landau 奇点 ⟹ 奇异性可经系数体现,
           齐次 D-module 界不适用, 按 physical 处理并标注 *)
        If[spuriousInfo[pole]["spurious"] &&
           AnyTrue[landau, Abs[N[pole - #]] < 10^-9 &],
            spuriousInfo[pole]["spurious"] = False;
            spuriousInfo[pole]["landau"] = True;
            Print["  pole ", N[pole], ": Landau override — family threshold, ",
                "D-module bound inapplicable (Joint case)"]];
    , {pole, cand}];

    dInf = Quiet[InfinityDegreeBound[Ad, var]];
    Print["d_infinity = ", dInf];

    (* ---- 官方 BootstrapAnsatz (Steps 1-6) ---- *)
    bs = TimeConstrained[BootstrapAnsatz[Ad, var, "Kmax" -> 8], 300, $Aborted];
    If[bs === $Aborted,
        Print["[BootstrapAnsatz] TIMEOUT"],
        Print["[BootstrapAnsatz] singularities: ", N[bs["Singularities"]],
            ", d∞=", bs["InfinityDegree"], ", freeParams=", bs["FreeParameters"]]];

    (* ---- 拟设陈述 ---- *)
    Print["--- ansatz at d=", dVal, " ---"];
    Print["c_i(s) = Σ_a Σ_{k=1}^{K_a} c_{i,a,k}/(s-s_a)^k + Σ_{m=0}^{d_inf} p_{i,m} s^m"];
    totalFree = Length[basis] * (dInf + 1);
    Do[
        If[!KeyExistsQ[spuriousInfo, pole], Continue[]];
        If[TrueQ[spuriousInfo[pole]["failed"]],
            anyPhysical = True;
            Print["  pole s=", N[pole], " ANALYSIS-FAILED (non-Fuchsian): ",
                "no D-module bound — tails unbounded"];
            Continue[]];
        expo = spuriousInfo[pole]["exponents"];
        If[spuriousInfo[pole]["spurious"],
            Module[{Ka = spuriousInfo[pole]["K_a"],
                    dimV = spuriousInfo[pole]["dim"]},
                If[!IntegerQ[Ka] || !IntegerQ[dimV],
                    anyPhysical = True;
                    Print["  pole s=", N[pole], " SPURIOUS-UNBOUNDED: no stabilized bound"];
                ,
                    totalFree += dimV;
                    Print["  pole s=", N[pole], " SPURIOUS: K_a=", Ka,
                        ", dim(V_a)=", dimV, " (jet 消去矩阵)"];
                ];
            ],
            anyPhysical = True;
            Print["  pole s=", N[pole], " PHYSICAL (λ=", expo,
                "): no D-module bound — tails unbounded",
                If[TrueQ[spuriousInfo[pole]["landau"]],
                    " [Landau override: D-module spurious, K_a=" <>
                    ToString[spuriousInfo[pole]["K_a"]] <> "]", ""]];
        ];
    , {pole, cand}];
    Print["  polynomial part: p_{i,m} free, m=0..", dInf, " (", Length[basis],
        " components)"];
    Print["  TOTAL FREE PARAMS: ", If[anyPhysical, "∞ (physical poles present)", totalFree]];

    (* ---- IBP 交叉验证 ---- *)
    Print["--- IBP cross-check at d=", dVal, " ---"];
    targets = Select[targetsAll,
        MemberQ[Union@Cases[ibp, "j"[___], Infinity], #] && !MemberQ[basis, #] &];
    targets = Take[targets, UpTo[4]];
    If[targets === {}, Print["  (no non-master targets available)"]; Return[]];

    redT = TimeConstrained[SymbolicReduce[ibp, targets, basis], 300, $Aborted];
    If[redT === $Aborted, Print["  cross-check SymbolicReduce TIMEOUT"]; Return[]];

    Do[
        Module[{expr0 = t /. redT, leaks, ctab = <||>},
            leaks = Complement[Union@Cases[expr0, "j"[___], Infinity], basis];
            If[leaks =!= {},
                Print["  target ", t, ": NOT covered by seed depth (leaks ", leaks,
                    ") — skip"]; Continue[]];
            Print["  target ", t, " ="];
            Do[
                Module[{c0},
                    c0 = Together[Coefficient[expr0, mm]];
                    If[c0 === 0, Continue[]];
                    ctab[mm] = c0;
                    Print["    + (", c0, ") * ", mm];
                ],
                {mm, basis}];
            (* 固定 d 后逐项检查 *)
            Do[
                If[!KeyExistsQ[ctab, mm], Continue[]];
                Module[{c0 = ctab[mm], cd, poles, degDiff, pos, viol},
                    cd = Together[c0 /. $d -> dVal];
                    If[cd === 0, Continue[]];
                    poles = PoleList[cd, var];
                    degDiff = Exponent[Numerator[cd], var] -
                        Exponent[Denominator[cd], var];
                    Print["    check c[", mm, "] (d=", dVal, ") = ", cd];
                    Print["      actual poles: ", poles,
                        ", deg(num)-deg(den) = ", degDiff];
                    (* (a) 极点集 ⊆ 候选集 *)
                    Do[
                        pos = Select[cand, Abs[N[# - p[[1]]]] < 10^-9 &];
                        If[pos === {},
                            Print["      VIOLATION(a): pole at ", var, "=",
                                p[[1]], " NOT in candidate set ", N[cand]],
                            (* (b) 表观点极点阶: 界取 jet 消去矩阵涌现的 K_a
                               (整体阶界; 旧的逐分量本征值界在非对角 R 下不正确) *)
                            If[KeyExistsQ[spuriousInfo, pos[[1]]] &&
                               spuriousInfo[pos[[1]]]["spurious"],
                                Module[{bound = spuriousInfo[pos[[1]]]["K_a"]},
                                    If[IntegerQ[bound] && p[[2]] > bound,
                                        Print["      VIOLATION(b): pole order ", p[[2]],
                                            " > predicted bound ", bound,
                                            " at spurious s=", N[pos[[1]]]],
                                        Print["      OK: pole order ", p[[2]],
                                            " ≤ bound ", bound, " at s=", N[pos[[1]]]]];
                                ],
                                Print["      OK: pole at physical/regular point s=",
                                    N[pos[[1]]], " (no D-module bound)"]];
                        ];
                    , {p, poles}];
                    (* (c) 无穷远 *)
                    If[degDiff > dInf,
                        Print["      VIOLATION(c): polynomial growth ", degDiff,
                            " > d_inf ", dInf],
                        Print["      OK: growth ", degDiff, " ≤ d_inf ", dInf]];
                ],
                {mm, basis}];  (* 只检查 DE 基分量 *)
        ],
        {t, targets}];
];

(* ============================================================ *)
(* 族配置与主循环                                                  *)
(* ============================================================ *)
famIndex[f_String] := "j"[f, ##] &;

configs = <|
    "bub1" -> <|
        "top" -> Topology["bub1", {m -> 1}],
        "var" -> s, "depth" -> 3,
        "basis" -> {"j"["bub1", 1, 1], "j"["bub1", 1, 2]},
        "targets" -> {"j"["bub1", 2, 1], "j"["bub1", 1, 3], "j"["bub1", 2, 2], "j"["bub1", 3, 1]},
        "dvals" -> {4, 6}|>,
    "bub10" -> <|
        "top" -> Topology["bub10", {msq -> 1}],
        "var" -> s, "depth" -> 3,
        "derivMode" -> "true", "masses" -> {1, 0},
        (* D2 无质量: j[0, n≥1] 是无质量蝌蚪, 维数正规化下为 0 *)
        "ibpRules" -> {HoldPattern["j"[f_, 0, n_ /; n >= 1]] :> 0},
        (* s=1 = (m1+m2)² 阈值: d=6 主积分基解析 (D-module spurious) 但为
           族 Landau 奇点 — Joint 情形, 齐次界不适用 *)
        "landau" -> {1},
        "basis" -> {"j"["bub10", 1, 1], "j"["bub10", 1, 2]},
        "targets" -> {"j"["bub10", 2, 1], "j"["bub10", 1, 3], "j"["bub10", 2, 2], "j"["bub10", 3, 1]},
        "dvals" -> {4, 6}|>,
    "bub11" -> <|
        "top" -> Topology["bub11", {msq -> 1}],
        "var" -> s, "depth" -> 4,
        "ibpRules" -> {HoldPattern["j"[f_, 0, 1]] :> "j"[f, 1, 0]},
        "derivMode" -> "true", "masses" -> {1, 1},
        "basis" -> {"j"["bub11", 1, 1], "j"["bub11", 1, 2]},
        "targets" -> {"j"["bub11", 2, 1], "j"["bub11", 1, 3], "j"["bub11", 2, 2], "j"["bub11", 3, 1]},
        "dvals" -> {4, 6}|>,
    "Tri" -> <|
        "top" -> Topology["Tri", {msq -> 0, s2 -> 8, s3 -> 0}],
        "var" -> s1, "depth" -> 4,
        "basis" -> {"j"["Tri", 1, 1, 0], "j"["Tri", 1, 0, 1], "j"["Tri", 1, 1, 1]},
        "targets" -> {"j"["Tri", 1, 1, 2], "j"["Tri", 1, 2, 1], "j"["Tri", 2, 1, 1], "j"["Tri", 1, 1, 3]},
        "dvals" -> {4}|>,
    "bub00" -> <|
        "top" -> Topology["bub00"],
        "var" -> s, "depth" -> 2,
        "basis" -> {"j"["bub00", 1, 1]},
        "targets" -> {"j"["bub00", 1, 2], "j"["bub00", 1, 3], "j"["bub00", 2, 1]},
        "dvals" -> {4, 6}|>
|>;

(* 命令行族筛选 (由包装脚本设置 $FamSel) *)
sel = $FamSel;
If[!ListQ[sel] || sel === {}, sel = Keys[configs]];
Print["[driver] families to run: ", sel];

Do[
    If[!KeyExistsQ[configs, fam], Print["[skip] unknown family ", fam]; Continue[]];
    Module[{cfg = configs[fam], top},
        top = cfg["top"];
        If[top === $Failed || !TopologyObjectQ[top],
            Print["[FAIL] topology for ", fam, " unavailable"]; Continue[]];
        $famOK = False;
        AnalyzeFamily[fam, top, cfg["var"], cfg["targets"], cfg["dvals"],
            cfg["depth"], Lookup[cfg, "basis", None],
            Lookup[cfg, "ibpRules", {}],
            Lookup[cfg, "derivMode", "naive"],
            Lookup[cfg, "masses", {}],
            Lookup[cfg, "landau", {}]];
        If[!TrueQ[$famOK],
            Print["[FAIL] ", fam, " did not complete cleanly — moving on"]];
    ],
    {fam, sel}];

Print["\n[driver] ALL DONE."];
