(* ::Package:: *)
(* DimBootstrap.wl — 维数 Reduction Bootstrap 核心工具 *)
(* 检验 ReductionBootstrap-Dimension.md 的算法纲领:
     §2 候选极点集 (子图发散 + Gamma 前置因子 + 角点)   → CandidateDimPoles
     §3 约化系数的 Laurent 数据                          → LaurentData / PoleOrders
     §5 例外维数与主积分内禀约束                          → ExceptionalDimCheck
     §6 符号 d 约化 + 极点包含性检验                      → VerifyDimBootstrap
   依赖: FIDev (FIFam/FIIBP/FIDE)。运行前先 Get FIDev.wl。
   运行方式: MSYS_NO_PATHCONV=1 wsl math -script "..." *)

(* ============================================================ *)
(* 1. 符号约化: 在 Q(d, kinematics) 上精确行约化                    *)
(* ============================================================ *)

SymbolicReduceD::nodata = "Target integral `1` does not appear in the IBP system with the given seed parameters. Try increasing r or s in IBPSeeds.";
SymbolicReduceD::underdet = "System has `1` equations for `2` non-master integrals; `3` target(s) could not be resolved: `4`. Try larger IBP seeds (r/s) or check the master basis.";
SymbolicReduceD::zeroCol = "Integral `1` has zero coefficients in all IBP equations (column is null). It may be in a different sector. Increase r.";

SymbolicReduceD[ibpEqs_List, targets_List, masters_List] := Module[{
    allInts, nonMasters, ntotal, nn, nm,
    atom, atomToInt, intToAtom, ibpAtom,
    mat, rhs, rref, nr, pivots, pivotsDesc,
    exprMap, pivotCol, k, expr, subExpr,
    missingTargets, unresolvable
},
    nonMasters = Complement[Union[Cases[ibpEqs, "j"[___], Infinity], targets], masters];
    allInts = Join[nonMasters, masters];
    nn = Length[nonMasters]; nm = Length[masters]; ntotal = nn + nm;
    If[nn == 0, Return[Table[t -> t, {t, targets}]]];

    missingTargets = Select[targets, FreeQ[ibpEqs, #] &];
    If[missingTargets =!= {},
        Message[SymbolicReduceD::nodata, First[missingTargets]];
    ];

    (* 原子化: 将积分替换为唯一符号，避免 CoefficientArrays 分解 j[...] *)
    atom = Table[Unique["ji"], ntotal];
    atomToInt = AssociationThread[atom, allInts];
    intToAtom = AssociationThread[allInts, atom];
    ibpAtom = ibpEqs /. intToAtom;

    {rhs, mat} = CoefficientArrays[ibpAtom, atom];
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
    Do[exprMap[atom[[nn + i]]] = intToAtom[masters[[i]]], {i, nm}];
    Do[If[!KeyExistsQ[exprMap, atom[[i]]], exprMap[atom[[i]]] = atom[[i]]], {i, nn}];
    pivotsDesc = Reverse[SortBy[pivots, First]];
    Do[
        {pivotCol, ri} = pivotsDesc[[idx]];
        expr = -rref[[ri, ntotal + 1]];
        Do[If[rref[[ri, k]] =!= 0,
            subExpr = exprMap[atom[[k]]];
            If[subExpr =!= 0, expr = expr - rref[[ri, k]] * subExpr]
        ], {k, pivotCol + 1, ntotal}];
        exprMap[atom[[pivotCol]]] = Together[expr],
        {idx, Length[pivotsDesc]}];

    unresolvable = Select[targets, !KeyExistsQ[intToAtom, #] || !KeyExistsQ[exprMap, intToAtom[#]] &];
    If[unresolvable =!= {} && nr < nn,
        Message[SymbolicReduceD::underdet, nr, nn,
            Length[unresolvable], unresolvable[[;; Min[3, Length[unresolvable]]]]];
    ];

    Table[With[{ta = Lookup[intToAtom, targets[[i]]]},
        If[ta =!= Missing["KeyAbsent"] && KeyExistsQ[exprMap, ta],
            targets[[i]] -> Together[(exprMap[ta] /. atomToInt)],
            Nothing]
    ], {i, Length[targets]}]
];



(* ============================================================ *)
(* 2. 系数提取 + d 极点                                          *)
(* ============================================================ *)

MasterCoeffData[expr_, masters_List, dvar_Symbol] :=
    DeleteCases[
        Table[
            With[{c = Together[Coefficient[expr, m]]},
                If[c === 0, Nothing,
                    <|"Master" -> m, "Coeff" -> c,
                      "Poles" -> With[{raw = dvar /. Solve[Denominator[c] == 0, dvar]},
                          Sort[DeleteDuplicates[
                              Select[If[ListQ[raw], raw, {raw}], NumericQ]
                          ]]
                      ]|>
                ]
            ], {m, masters}],
        _?(# === $Failed &)
    ];

(* 极点阶: 负 = pole, 正 = 零点阶, 0 = 正则非零, +Infinity = 恒零 *)
PoleOrders[c_, dvar_Symbol, dstar_] := Module[{ser, ord},
    If[c === 0, Return[+Infinity]];
    ser = Series[c, {dvar, dstar, 3}];
    If[ser === 0, Return[+Infinity]];
    (* SeriesData[[4]] = 首项指数分子, SeriesData[[6]] = 分母; ord = -n/d *)
    ord = -ser[[4]]/ser[[6]];
    If[!NumericQ[ord] || ord === -Infinity, 0, Round[ord]]
];

(* ============================================================ *)
(* 3. 候选极点集: 子图发散 + Gamma 前置因子 + 角点                  *)
(* ============================================================ *)

(* 子集 sub 所含独立圈数: 出现于 ≥2 个传播子的圈动量数目 (对本项目拓扑精确) *)
LoopCountSubset[sub_List, pdList_List, loopMom_List] :=
    Count[loopMom, lm_ /; Count[sub, a_ /; !FreeQ[pdList[[a]], lm]] >= 2];

CandidateDimPoles[top_, ints_List, dvar_Symbol, dMax_] := Module[{
    pdList = PDList[top], loopMom = LoopMom[top], L = Length[LoopMom[top]],
    cand = {}, nus, N, P, kMax, sub, LS, NS
},
    Do[
        (* 积分指标 (去掉族名) *)
        nus = Rest[List @@ intItem];
        If[!AllTrue[nus, IntegerQ], Continue[]];
        N = Total[nus];
        P = Length[nus];

        (* (a)整图 Gamma 前置因子: d = 2(N+k)/L, k ≥ 0 *)
        kMax = Ceiling[L * dMax / 2];
        Do[AppendTo[cand, 2 (N + k) / L], {k, 0, kMax}];

        (* (b) 角点/端点 (Gamma(d/2 - nu) 型): d = 2 nu_a - 2 k *)
        Do[AppendTo[cand, 2 nus[[a]] - 2 k], {a, P},  {k, 0, Ceiling[dMax/2]}];

        (* (c) 含圈的连通子图: d = 2(N_S + k)/L_S *)
        Do[
            LS = LoopCountSubset[sub, pdList, loopMom];
            If[LS >= 1,
                NS = Total[nus[[sub]]];
                kMax = Ceiling[LS * dMax / 2];
                Do[AppendTo[cand, 2 (NS + k) / LS], {k, 0, kMax}]
            ],
            {sub, Subsets[Range[P], {2, P}]}],
        {intItem, ints}];

    (* 过滤: 物理区域 d ≥ 2, 只保留整数值, 去重排序 *)
    Sort[DeleteDuplicates[Select[cand, # >= 2 && IntegerQ[#] &]]]
];

(* ============================================================ *)
(* 4. Laurent 数据                                              *)
(* ============================================================ *)

LaurentData[c_, dvar_Symbol, dstar_, order_] := Module[{ser},
    ser = Series[c, {dvar, dstar, order}];
    {First /@ Cases[ser, a_. (dvar - dstar)^b_. :> {b, a}, Infinity],
     Normal[ser]}
];

(* ============================================================ *)
(* 5. 约化一致性: 代回 IBP 方程组                                *)
(* ============================================================ *)

VerifyReduction[ibpEqs_List, reductions_List] := Module[{eqs, res, resMax, numRules},
    eqs = ibpEqs /. reductions;
    (* 替换数值: 先消去可能存在的未求值 LinearSolve/RowReduce (来自 TadpoleReduction 在符号 d 下的残留) *)
    numRules = {$d -> 7/3, s -> 3/2, m1 -> 1, msq -> 1,
                M1 -> 5/2, M2 -> 5/2, M3 -> 5/2, m -> 1, m2 -> 1, m3 -> 1};
    eqs = eqs /. numRules;
    (* 强制求值 LinearSolve *)
    eqs = eqs /. HoldPattern[LinearSolve[args__]] :> LinearSolve[args];
    res = DeleteCases[eqs, 0];
    If[res === {}, 0,
        resMax = Max[Abs /@ res]
    ]
];

(* ============================================================ *)
(* 5b. 符号-d 主积分基探测 + 自适应约化                               *)
(* ============================================================ *)

(* 扇区底积分: 每个扇区中指标全为 1 (出现) 或 0 (不出现) 的积分 *)
SectorBaseIntegrals[top_, ibpEqs_List] := Module[{
    pdList = PDList[top], allInts, fam, P, sectors, intIdx
},
    allInts = Union[Cases[ibpEqs, "j"[___], Infinity]];
    (* 从 IBP 系统中的第一个积分提取注册族名 (j["fam",...] → "fam") *)
    fam = allInts[[1, 1]];
    P = Length[pdList];
    intIdx[int_] := Rest[List @@ int];
    sectors = DeleteDuplicates[
        With[{idx = intIdx[ii]},
            Select[Range[P], idx[[#]] > 0 &]
        ] & /@ allInts
    ];
    Sort[Table[
        "j"[fam, Sequence @@ Table[If[MemberQ[sec, k], 1, 0], {k, P}]],
        {sec, sectors}
    ]]
];

(* 自适应符号约化: 从 rStart 起步，若 targets 中某些不可解则自动递增 r *)
(* 返回 {约化结果列表, 使用的 r} *)
SymbolicReduceAuto[top_, sector_List, rStart_Integer, sSeed_Integer,
    masters_List, targets_List, kin_: {}, maxR_: 6] := Module[{
    r = rStart,
    seeds, ibp, ibpK, red, redMap, unresolved
},
    While[r <= maxR,
        seeds = IBPSeeds[sector, r, sSeed];
        ibp = GenerateIBPSeeds[top, seeds];
        ibp = ZeroSectorFilter[ibp, PDList[top], SPRule[top], LoopMom[top], ExtMom[top]];
        ibp = TadpoleReduction[ibp, PDList[top], LoopMom[top], ExtMom[top]];
        ibpK = If[kin === {}, ibp, ibp /. kin];
        red = SymbolicReduceD[ibpK, targets, masters];
        redMap = Association[red];
        unresolved = Select[targets, !KeyExistsQ[redMap, #] &];
        If[unresolved === {}, Return[{red, r}]];
        r++
    ];
    Print["SymbolicReduceAuto: unresolved ", Length[unresolved], " targets at maxR=", maxR];
    Print["  Unresolved: ", Take[unresolved, UpTo[5]]];
    {red, r - 1}
];

VerifyDimBootstrap[top_, sector_List, rSeed_Integer, sSeed_Integer,
    masters_List, targets_List, kin_List, dMax_] := Module[{
    seeds, ibp, ibpK, allF, red, resolved, data, candidate, actual, pass, res,
    fam = TopologyNameOf[top]
},
    seeds = IBPSeeds[sector, rSeed, sSeed];
    ibp = GenerateIBPSeeds[top, seeds];
    ibp = ZeroSectorFilter[ibp, PDList[top], SPRule[top], LoopMom[top], ExtMom[top]];
    ibp = TadpoleReduction[ibp, PDList[top], LoopMom[top], ExtMom[top]];

    ibpK = If[kin === {}, ibp, ibp /. kin];
    red = SymbolicReduceD[ibpK, targets, masters];
    resolved = Cases[red, _ -> _];
    If[resolved === {},
        Return[<|"Family" -> fam, "Masters" -> masters, "Targets" -> targets,
            "Error" -> "No targets resolved", "Reductions" -> {}|>]
    ];

    (* 一致性: 残差 *)
    res = VerifyReduction[ibpK, resolved];

    (* 候选极点集: 系统全部积分 *)
    allF = LaportaSort@Union@Cases[ibpK, "j"[___], Infinity];
    candidate = CandidateDimPoles[top, allF, $d, dMax];

    (* 实际极点: 所有系数 *)
    actual = Sort[DeleteDuplicates[Flatten[
        (MasterCoeffData[resolved[[i, 2]], masters, $d] /. <|"Poles" -> p_|> :> p) /@ Range[Length[resolved]]
    ]]];
    actual = Select[actual, # >= 2 &];

    pass = Complement[actual, candidate] === {};

    <|
        "Family" -> fam, "Masters" -> masters, "Targets" -> targets,
        "CandidatePoles" -> candidate, "ActualPoles" -> actual,
        "Inclusion" -> pass, "ReductionResidual" -> res,
        "Reductions" -> resolved, "UnresolvedTargets" -> Complement[targets, resolved[[All, 1]]]
    |>
];

TopologyNameOf[top_] := top[[1]];

