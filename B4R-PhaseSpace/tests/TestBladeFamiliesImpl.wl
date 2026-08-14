(* TestBladeFamiliesImpl.wl — Blade 后端多族 Bootstrap 实现 (由包装脚本 Get) *)
(* 前置: FIDev + BootstrapPhaseSpace + Blade 已加载, Global` 遮蔽已清除, $FamSel 已设置 *)

(* 2026-08-11 用户指示: IBP/BLReduce 交叉验证属开发期一次性工作, 不再重复。
   置 False 可重新启用文件末尾的 BLReduce cross-check。 *)
$SkipCrossCheck = True;

(* eps -> $d 转换 *)
epsTod[expr_] := expr /. Blade`eps -> (4 - $d)/2 /. eps -> (4 - $d)/2;

(* 有理函数极点+阶 *)
PoleListB[rat_, var_Symbol] := Module[{den, fl, out = {}},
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

NonNegIntQB[x_] := IntegerQ[x] && x >= 0;

(* ============================================================ *)
(* BladeAnalyzeFamily — 单族 Blade 后端流水线                      *)
(* ============================================================ *)
BladeAnalyzeFamily[fam_String, top_, var_Symbol, blTargets_List, dVals_List,
    landau_List:{}] :=
Module[{
    pd, sprule, lm, em, sector, cons, blFam, deRes, masters, invs, diffeq,
    A, ii, pos, cand, Ad, expo, isSpur, tail, dInf, bs,
    spuriousInfo, totalFree, anyPhysical, dVal, analysisByD,
    red, blMasters, targetRules, t, expr0, ctab
},
    Print["\n########## FAMILY (Blade): ", fam, " ##########"];
    pd = PDList[top]; sprule = SPRule[top]; lm = LoopMom[top]; em = ExtMom[top];
    sector = TopSector[top]; cons = MomCons[top];
    Print["[setup] PD = ", pd];
    Print["[setup] SPRule = ", sprule, ", MomCons = ", cons];
    Print["[setup] DE variable = ", var];

    (* ---- Blade 族定义 + DE ---- *)
    blFam = Symbol["BLF" <> fam];
    Quiet[Blade`BLFamilyDefine[blFam, 4 - 2*eps,
        pd, lm, em, cons, sprule, sector, {}]];

    deRes = TimeConstrained[
        Blade`BLDifferentialEquation[{var}, "PreferredMI" -> "Dot"],
        300, $Aborted];
    If[deRes === $Aborted,
        Print["[FAIL] BLDifferentialEquation TIMEOUT (>300s; Blade /tmp 缓存保留, 重跑可续)"]; Return[$Failed]];
    {masters, invs, diffeq} = deRes;
    Print["[blade] masters N = ", Length[masters], ": ", masters];
    Print["[blade] invs = ", invs];

    pos = FirstPosition[invs, var, {0}][[1]];
    If[pos === 0 || pos > Length[diffeq],
        Print["[FAIL] variable ", var, " not found in invs"]; Return[$Failed]];
    A = Together[epsTod[diffeq[[pos]]]];
    Print["[A] matrix (symbolic $d, from Blade):"];
    Do[Print["   row ", ii, ": ", A[[ii]]], {ii, Length[A]}];

    cand = Quiet[CandidateSingularities[A, var][[1]]];
    Print["[A] candidate poles (symbolic $d): ", cand];

    analysisByD = <||>;

    (* ---- 每个 d 值 ---- *)
    Do[
        Print["\n===== [", fam, " / Blade] d = ", dVal, " ====="];
        Ad = Quiet[Together[A /. $d -> dVal]];
        If[!FreeQ[Ad, DirectedInfinity | Indeterminate | ComplexInfinity],
            Print["A singular at d=", dVal,
                " (eps-pole in masters) — skip this d"]; Continue[]];
        Print["A(d=", dVal, "):"];
        Do[Print["   row ", ii, ": ", Ad[[ii]]], {ii, Length[Ad]}];

        cand = Quiet[CandidateSingularities[Ad, var][[1]]];
        Print["candidate poles: ", N[cand]];

        spuriousInfo = <||>;
        Do[
            {expo, _} = Quiet[LocalExponents[Ad, var, pole]];
            If[expo === {} || !VectorQ[N[expo], NumericQ],
                Print["  pole ", pole, ": exponents unavailable (", expo,
                    ") — non-Fuchsian; no D-module bound"];
                spuriousInfo[pole] = <|"exponents" -> {}, "spurious" -> False,
                    "failed" -> True|>;
                Continue[]];
            tail = TimeConstrained[
                Quiet[AdmissibleTailSpace[Ad, var, pole, "Kmax" -> 8]], 120, $Aborted];
            If[tail === $Aborted || !AssociationQ[tail],
                Print["  pole ", pole, ": tail analysis TIMEOUT/failed"];
                spuriousInfo[pole] = <|"exponents" -> Rationalize[N[expo], 10^-9],
                    "spurious" -> False, "failed" -> True|>;
                Continue[]];
            (* 分类由包给出: 非负整数谱 + R 可对角化 + 无共振 log (2026-08-11 同步) *)
            spuriousInfo[pole] = <|"exponents" -> Rationalize[N[expo], 10^-9],
                "spurious" -> StringMatchQ[tail["Type"], "spurious" ~~ ___],
                "failed" -> False,
                "K_a" -> tail["K_a"],
                "dim" -> If[MatrixQ[tail["AdmissibleSpace"]],
                    Length[tail["AdmissibleSpace"]], Infinity]|>;
            Print["  pole ", N[pole], ": lambda=",
                spuriousInfo[pole]["exponents"], ", type=", tail["Type"],
                ", K_a=", tail["K_a"], ", dimHist=", tail["DimensionHistory"]];
            (* Landau 覆盖: Joint 情形 (纲领 §1), 齐次界不适用 *)
            If[spuriousInfo[pole]["spurious"] &&
               AnyTrue[landau, Abs[N[pole - #]] < 10^-9 &],
                spuriousInfo[pole]["spurious"] = False;
                spuriousInfo[pole]["landau"] = True;
                Print["  pole ", N[pole], ": Landau override — family threshold, ",
                    "D-module bound inapplicable (Joint case)"]];
        , {pole, cand}];

        dInf = Quiet[InfinityDegreeBound[Ad, var]];
        Print["d_infinity = ", dInf];

        bs = TimeConstrained[BootstrapAnsatz[Ad, var, "Kmax" -> 8], 300, $Aborted];
        If[bs === $Aborted,
            Print["[BootstrapAnsatz] TIMEOUT"],
            Print["[BootstrapAnsatz] singularities: ", N[bs["Singularities"]],
                ", dInf=", bs["InfinityDegree"],
                ", freeParams=", bs["FreeParameters"]]];

        (* ---- 拟设陈述 ---- *)
        Print["--- ansatz at d=", dVal, " ---"];
        Print["c_i(s) = Sum_a Sum_{k=1}^{K_a} c_{i,a,k}/(s-s_a)^k + Sum_{m=0}^{d_inf} p_{i,m} s^m"];
        totalFree = If[IntegerQ[dInf], Length[A] (dInf + 1), dInf];
        anyPhysical = False;
        Do[
            If[!KeyExistsQ[spuriousInfo, pole], Continue[]];
            If[TrueQ[spuriousInfo[pole]["failed"]],
                anyPhysical = True;
                Print["  pole s=", N[pole], " ANALYSIS-FAILED (non-Fuchsian): unbounded"];
                Continue[]];
            expo = spuriousInfo[pole]["exponents"];
            If[spuriousInfo[pole]["spurious"],
                Module[{Ka = spuriousInfo[pole]["K_a"],
                        dimV = spuriousInfo[pole]["dim"]},
                    If[!IntegerQ[Ka] || !IntegerQ[dimV],
                        anyPhysical = True;
                        Print["  pole s=", N[pole], " SPURIOUS-UNBOUNDED"];
                    ,
                        totalFree += dimV;
                        Print["  pole s=", N[pole], " SPURIOUS: K_a=", Ka,
                            ", dim(V_a)=", dimV, " (jet)"];
                    ];
                ],
                anyPhysical = True;
                Print["  pole s=", N[pole], " PHYSICAL (lambda=", expo,
                    "): no D-module bound",
                    If[TrueQ[spuriousInfo[pole]["landau"]],
                        " [Landau override]", ""]];
            ];
        , {pole, cand}];
        Print["  polynomial part: p_{i,m}, m=0..", dInf, " (", Length[A], " components)"];
        Print["  TOTAL FREE PARAMS: ",
            If[anyPhysical, "inf (physical/unbounded poles present)", totalFree]];
        analysisByD[dVal] = <|"cand" -> cand, "info" -> spuriousInfo,
            "dInf" -> dInf|>;
    , {dVal, dVals}];

    (* ---- BLReduce 交叉验证 (开发期一次性, 见 $SkipCrossCheck) ---- *)
    If[!TrueQ[$SkipCrossCheck],
    Print["\n--- BLReduce cross-check ---"];
    blMasters = masters;  (* DE 基 *)
    targetRules = TimeConstrained[
        Blade`BLReduce[Blade`BL[blFam, #] & /@ blTargets], 600, $Aborted];
    If[targetRules === $Aborted,
        Print["  BLReduce TIMEOUT"];
    ,
        If[Length[targetRules] =!= Length[blTargets],
            targetRules = Table[
                First[Blade`BLReduce[{Blade`BL[blFam, tt]}]], {tt, blTargets}]];
        Do[
            expr0 = epsTod[targetRules[[t]]];
            ctab = Table[Together[Coefficient[expr0, blMasters[[ii]]]],
                {ii, Length[blMasters]}];
            Print["  target ", blTargets[[t]], " ="];
            Do[
                If[ctab[[ii]] =!= 0,
                    Print["    + (", ctab[[ii]], ") * ", blMasters[[ii]]]];
            , {ii, Length[blMasters]}];
            (* 每个 d 值检查极点结构 *)
            Do[
                If[!KeyExistsQ[analysisByD, dVal], Continue[]];
                Module[{candD = analysisByD[dVal]["cand"],
                        infoD = analysisByD[dVal]["info"],
                        dInfD = analysisByD[dVal]["dInf"]},
                    Print["    at d=", dVal, ":"];
                    Do[
                        Module[{cd, poles, degDiff},
                            cd = Quiet[Together[ctab[[ii]] /. $d -> dVal]];
                            If[!FreeQ[cd, DirectedInfinity | Indeterminate],
                                Print["      c[", ii, "] singular at d=", dVal];
                                Continue[]];
                            If[cd === 0, Continue[]];
                            poles = PoleListB[cd, var];
                            degDiff = Exponent[Numerator[cd], var] -
                                Exponent[Denominator[cd], var];
                            Print["      c[", ii, "] = ", cd, ", poles: ", poles,
                                ", growth: ", degDiff];
                            Do[
                                Module[{pos2},
                                    pos2 = Select[candD, Abs[N[# - p[[1]]]] < 10^-9 &];
                                    If[pos2 === {},
                                        Print["      VIOLATION(a): pole at ", p[[1]],
                                            " NOT in candidate set ", N[candD]],
                                        If[KeyExistsQ[infoD, pos2[[1]]] &&
                                           infoD[pos2[[1]]]["spurious"],
                                            Module[{bound},
                                                bound = infoD[pos2[[1]]]["K_a"];
                                                If[IntegerQ[bound] && p[[2]] > bound,
                                                    Print["      VIOLATION(b): order ",
                                                        p[[2]], " > bound ", bound,
                                                        " at spurious s=", N[pos2[[1]]]],
                                                    Print["      OK: order ", p[[2]],
                                                        " <= bound ", bound,
                                                        " at s=", N[pos2[[1]]]]];
                                            ],
                                            Print["      OK: pole at physical point s=",
                                                N[pos2[[1]]]]];
                                    ]];
                            , {p, poles}];
                            If[IntegerQ[dInfD],
                                If[degDiff > dInfD,
                                    Print["      VIOLATION(c): growth ", degDiff,
                                        " > d_inf ", dInfD],
                                    Print["      OK: growth ", degDiff,
                                        " <= d_inf ", dInfD]]];
                        ],
                    {ii, Length[blMasters]}];
                ];
            , {dVal, dVals}];
        , {t, Length[blTargets]}];
    ];
    ]; (* end If[!$SkipCrossCheck] *)

    Print["########## END ", fam, " ##########"];
    $famOK = True;
];

(* ============================================================ *)
(* 族配置: 从 FIDev Topology 提取 Blade 族参数                      *)
(* ============================================================ *)
bladeConfigs = <|
    "bub00" -> <|
        "top" -> Topology["bub00"],
        "var" -> s, "dvals" -> {4, 6},
        "targets" -> {{1, 2}, {1, 3}, {2, 1}, {2, 2}}|>,
    "bub1" -> <|
        "top" -> Topology["bub1", {m -> 1}],
        "var" -> s, "dvals" -> {4, 6},
        "targets" -> {{2, 1}, {1, 3}, {2, 2}, {3, 1}}|>,
    "bub10" -> <|
        "top" -> Topology["bub10", {msq -> 1}],
        "var" -> s, "dvals" -> {4, 6},
        "landau" -> {1},
        "targets" -> {{2, 1}, {1, 3}, {2, 2}, {3, 1}}|>,
    "bub11" -> <|
        "top" -> Topology["bub11", {msq -> 1}],
        "var" -> s, "dvals" -> {4, 6},
        "targets" -> {{2, 1}, {1, 3}, {2, 2}, {3, 1}}|>,
    "Tri" -> <|
        "top" -> Topology["Tri", {msq -> 0, s2 -> 8, s3 -> 0}],
        "var" -> s1, "dvals" -> {4, 6},
        (* s1=8=s2 是族 Landau 点但 masters (两 bubble) 解析 — "Landau only" 情形 *)
        "landau" -> {8},
        "targets" -> {{1, 1, 2}, {1, 2, 1}, {2, 1, 1}, {1, 1, 3}}|>
|>;

Do[
    If[!KeyExistsQ[bladeConfigs, fam],
        Print["[skip] unknown family ", fam]; Continue[]];
    Module[{cfg = bladeConfigs[fam], top},
        top = cfg["top"];
        If[top === $Failed || !TopologyObjectQ[top],
            Print["[FAIL] topology for ", fam, " unavailable"]; Continue[]];
        $famOK = False;
        BladeAnalyzeFamily[fam, top, cfg["var"], cfg["targets"], cfg["dvals"],
            Lookup[cfg, "landau", {}]];
        If[!TrueQ[$famOK],
            Print["[FAIL] ", fam, " did not complete cleanly — moving on"]];
    ],
    {fam, $FamSel}];

Print["\n[driver] ALL DONE (Blade backend)."];
