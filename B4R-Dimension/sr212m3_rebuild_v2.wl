(* sr212m3_rebuild_v2.wl — 修复后 FIDev: SR212m3 8×8 raising/lowering DRR 重建 + 全族分析 *)
(* 2026-08-14: TODO3 — 用修复后 U (SortBy 修复) 重建 8×8 CM, 重做 det/零向量/吸收,
   重估 L=2 DRR 闭合 (旧 2/3 残差可能随修复消失) *)
(* 输出: sr212m3_drr8_v2.mx (raising), sr212m3_lowering_v2.mx (lowering) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
seeds = Rest /@ (List @@ # & /@ masters);
normD = {x_Symbol /; SymbolName[x] === "d" :> d};
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* ═══════════ [1] Raising 8×8 (修复后 FIDRR) ═══════════ *)
Print["### [1] Raising DRR (fixed FIDRR) ###"];
t0 = AbsoluteTime[];
drR = TimeConstrained[DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds,
      Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted, Print["RAISING TIMEOUT"]; Quit[]];
If[!AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"], Print["RAISING FAILED: ", drR]; Quit[]];
CM = drR["CMatrix"] /. normD;
effR = drR["BladeMasters"];
Print["  dims: ", Dimensions[CM], "  BladeMasters: ", Length[effR],
      "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
If[Length[effR] != 8, Print["  WARNING: fallback to ", Length[effR], " masters: ",
    cleanName /@ Complement[effR, masters]]];
Print["  R8 row 1 (tadpole^2, 期望 ((d-2)^2/(4 msq^2),0,..)): ", Together[CM[[1]]]];
Print["  R8 row 2 (bubble.tadpole): ", Together[CM[[2]]]];
Print["  R8 row 5 (sunrise corner): ", Together[CM[[5]]]];
DumpSave["sr212m3_drr8_v2.mx", {CM, masters, effR, drR}];
Print["  saved sr212m3_drr8_v2.mx"];

(* ═══════════ [2] Lowering 8×8 (修复后 FIDRR) ═══════════ *)
Print["### [2] Lowering DRR (fixed FIDRR) ###"];
t0 = AbsoluteTime[];
drL = TimeConstrained[DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds,
      Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[drL === $Aborted, Print["LOWERING TIMEOUT"]; Quit[]];
If[!AssociationQ[drL] || !KeyExistsQ[drL, "CMatrix"], Print["LOWERING FAILED: ", drL]; Quit[]];
LM = drL["CMatrix"] /. normD;
effL = drL["BladeMasters"];
Print["  dims: ", Dimensions[LM], "  BladeMasters: ", Length[effL],
      "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
Print["  L8 row 1: ", Together[LM[[1]]]];
DumpSave["sr212m3_lowering_v2.mx", {LM, masters, effL, drL}];
Print["  saved sr212m3_lowering_v2.mx"];

(* ═══════════ [3] 交叉校验: R8 {1,5,6} 块 vs 已验证的 R3 (3-master ISP 基) ═══════════ *)
Print["### [3] cross-check: R8 rows {1,5,6} vs verified R3 (kin msq=1, s=3/2) ###"];
kinX = {msq -> 1, s -> 3/2};
If[Length[CM] == 8 && FileExistsQ["sr212_3m_extra_rules.mx"] &&
   FileExistsQ["sr212_3m_isp_rules_v3.mx"] && FileExistsQ["sr212_3m_isp_rules_v4.mx"],
  pm3 = {j[fam,1,0,1,0,0], j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1]};
  Get["sr212_3m_extra_rules.mx"];
  Get["sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; Clear[rulesA, mast, targets];
  Get["sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; Clear[rulesA, mast, targets];
  coeff3[nu_List] := Module[{tgt = j[fam, Sequence @@ nu], pos, expr},
    pos = First[FirstPosition[pm3, tgt, {0}]];
    If[pos > 0, Return[UnitVector[3, pos]]];
    Which[KeyExistsQ[rules3, tgt], expr = rules3[tgt],
          KeyExistsQ[rules4, tgt], expr = rules4[tgt],
          KeyExistsQ[fresh, tgt], expr = fresh[tgt],
          True, Return[$Missing[nu]]];
    Table[Together[Coefficient[expr, m]], {m, pm3}] /. kinX /. $d -> d
  ];
  ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
             {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
  uTerms[nu0_] := Table[
    kc = Times @@ MapThread[If[#1 > 0, nu0[[#2]], 1] &, {sh, Range[5]}];
    If[kc =!= 0, {kc, nu0 + sh}, Nothing], {sh, ushifts}];
  seeds3 = {{1,0,1,0,0}, {1,0,1,0,1}, {1,-1,1,-1,1}};
  R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, uTerms[sd]}], {sd, seeds3}];
  If[FreeQ[R3, _Missing],
    R8blk = (CM /. kinX)[[{1,5,6}, {1,5,6}]];
    Print["  R8[{1,5,6},{1,5,6}] (kin 1,3/2) = ", MatrixForm[Factor[R8blk]]];
    Print["  R3 (kin 1,3/2)             = ", MatrixForm[Factor[R3]]];
    Print["  MATCH? ", Together[R8blk - R3] === ConstantArray[0, {3, 3}]],
    Print["  R3 construction MISSING rules — skip cross-check"]];
];

(* ═══════════ [4] 闭合检查 C(d+2)L(d) / L(d-2)C(d) ═══════════ *)
If[Length[CM] == 8 && Length[LM] == 8,
  Print["### [4] Closure C(d+2)L(d), L(d-2)C(d) ###"];
  Id8 = IdentityMatrix[8];
  P = Together[(CM /. d -> d + 2) . LM - Id8];
  Q = Together[(LM /. d -> d - 2) . CM - Id8];
  Print["  C(d+2)L(d)-I 全零(符号)? ", Simplify[P == ConstantArray[0, {8, 8}]]];
  Print["  L(d-2)C(d)-I 全零(符号)? ", Simplify[Q == ConstantArray[0, {8, 8}]]];
  If[!Simplify[P == ConstantArray[0, {8, 8}]],
    Print["  P 对角: ", Diagonal[P]];
    Print["  P[1,1] = ", Together[P[[1,1]]]]];
  If[!Simplify[Q == ConstantArray[0, {8, 8}]],
    Print["  Q 对角: ", Diagonal[Q]]];
  Do[
    Print["  d=", d0, "  ||C(d+2)L(d)-I||=",
      N[Max[Abs[(CM /. d -> d0 + 2) . (LM /. d -> d0) - Id8]]],
      "  ||L(d-2)C(d)-I||=",
      N[Max[Abs[(LM /. d -> d0 - 2) . (CM /. d -> d0) - Id8]]]],
    {d0, {5, 6, 7, 11/2}}];
];

(* ═══════════ [5] det R8: 零点 / 极点成员测试 ═══════════ *)
If[Length[CM] == 8,
  Print["### [5] det R8 (raising, 两个运动学点) ###"];
  Do[
    kin = k;
    cmk = CM /. kin;
    Print["  kin ", kin];
    dt = TimeConstrained[Together[Det[Map[Together, cmk, {2}]]], 900, $Aborted];
    If[dt === $Aborted, Print["    det TIMEOUT"]; Continue[]];
    Print["    num: ", Factor[Numerator[dt]]];
    Print["    den: ", Factor[Denominator[dt]]];
    (* det 零点 *)
    zr = numRoots[Numerator[dt], d];
    Print["    零点: ", zr];
    (* 观测目标极点成员测试 *)
    Do[Print["    det(d=", d0, ")=0? ", Together[dt /. d -> d0] === 0],
      {d0, {0, 2/3, -2/3, -4/3, -2, 2, 4/3, 8/3, 3, 4, 5}}],
    {k, {{msq -> 7/3, s -> 11/5}, {msq -> 1, s -> 3/2}}}];
];

(* ═══════════ [6] 左零向量 ker R8(dstar) ═══════════ *)
If[Length[CM] == 8,
  Print["### [6] left null vectors ker R8(d*)^T ###"];
  Do[
    kin = k; cmk = CM /. kin;
    Do[
      R0 = Together[cmk /. d -> dstar];
      If[!MatrixQ[R0, NumericQ], R0 = N[R0, 40]];
      nul = NullSpace[Transpose[R0]];
      Print["  kin ", kin, "  d*=", dstar, "  nullity=", Length[nul],
        If[nul === {}, "", "  w=" <> ToString[Quiet[Rationalize[First[nul], 0]]]]],
      {dstar, {2, 4/3, 8/3, 3, 5, 0, 2/3, 4}}],
    {k, {{msq -> 7/3, s -> 11/5}, {msq -> 1, s -> 3/2}}}];
];

(* ═══════════ [7] 吸收检查: 高秩目标极点残量 (8-basis) vs ker R8 ═══════════ *)
Print["### [7] absorption: residues of pole targets (8-basis, kin msq=1,s=3/2) ###"];
If[Length[CM] == 8 && FileExistsQ["sr212_3m_highrank.mx"],
  Get["sr212_3m_highrank.mx"];
  hr = rulesA; Clear[rulesA, mast, targets];
  cmk = CM /. {msq -> 1, s -> 3/2};
  coeff8[nu_List] := Module[{tgt = j[fam, Sequence @@ nu], pos, expr},
    pos = First[FirstPosition[masters, tgt, {0}]];
    If[pos > 0, Return[UnitVector[8, pos]]];
    If[!KeyExistsQ[hr, tgt], Return[$Missing[nu]]];
    Table[Together[Coefficient[hr[tgt], m]], {m, masters}] /. $d -> d
  ];
  leadResidue[cvec_, d0_] := Module[{m, r, tc},
    tc = cvec;
    m = 0; r = cvec;
    (* 找最高极点阶: 从 1 往上试探 *)
    m = 1;
    While[m <= 3,
      r = Together[(d - d0)^m tc] /. d -> d0;
      If[FreeQ[r, ComplexInfinity | Indeterminate | DirectedInfinity] && !AnyTrue[Flatten[r], Not[NumericQ[#]] &],
        Return[{m, r}], m++]];
    {m, r}
  ];
  Do[
    nu = pt;
    c8 = coeff8[nu];
    If[!VectorQ[c8, NumericQ], Print["  ", nu, "  MISSING/符号 — skip"]; Continue[]];
    (* 极点 = 分母零点 (分量并集) *)
    pol = DeleteDuplicates[Flatten[numRoots[Denominator[Together[#]], d] & /@ c8]];
    Print["  target ", nu, "  极点: ", pol];
    Do[
      {ord, rv} = leadResidue[c8, d0];
      Print["    pole d0=", d0, "  order=", ord,
        "  residue=", ToString[Quiet[Rationalize[rv, 0]]]];
      (* 湮灭测试: r . R8(d0+2) 应 = 0 (符号/数值) *)
      W = Transpose[Together[cmk /. d -> d0 + 2]];
      ann = Together[rv . W];
      numVal = N[ann /. d -> d0 + 2];
      Print["      r.R8(d0+2) = ", numVal,
        "  吸收? ", If[FreeQ[numVal, ComplexInfinity | Indeterminate],
                      Max[Abs[numVal]] < 10^-6, " (奇点, 需 Limit)"],
        If[FreeQ[numVal, ComplexInfinity | Indeterminate] && Max[Abs[numVal]] >= 10^-6,
          "   ← 未吸收 (LHS=" <> ToString[Max[Abs[numVal]]] <> ")", ""]],
      {d0, pol}],
    {pt, {{1,-3,1,0,1}, {1,0,1,-3,1}, {1,-2,1,-1,1}, {1,-1,1,-2,1},
          {1,-5,1,0,1}, {1,-4,1,-1,1}, {1,-3,1,-2,1},
          {1,-6,1,0,1}, {1,-5,1,-1,1}, {1,-4,1,-2,1}}}];
];

Print["### ALL DONE ###"];
