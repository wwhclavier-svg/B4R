(* detL_analysis.wl — det L 零点 vs 高 dot 极点: 检验 "det L 齐次解" 假设 *)
(* 2026-08-14: 用户假设 — detL=0 处的齐次解能否解释高 dot 积分的约化系数 *)
(* 理论: 闭合 C(d+2)L(d)=I ==> det L(d) = 1/det R(d+2)  (零点 <-> det R 的 d-极点) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

normD = {x_Symbol /; SymbolName[x] === "d" :> d};
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* ═════════ [A] SR212m3: det L8 vs det R8 ═════════ *)
Print["### [A] SR212m3: det L8, det R8, det L = 1/det R(d+2)? ###"];
Get["../SR212m3/sr212m3_drr8_v2.mx"];      (* {CM, masters, effR, drR} *)
Get["../SR212m3/sr212m3_lowering_v2.mx"];  (* {LM, masters, effL, drL} *)
Do[
  kin = k;
  cmk = CM /. kin; lmk = LM /. kin;
  dtR = TimeConstrained[Together[Det[Map[Together, cmk, {2}]]], 900, $Aborted];
  dtL = TimeConstrained[Together[Det[Map[Together, lmk, {2}]]], 900, $Aborted];
  Print["  kin ", kin];
  Print["    det R8: num=", Factor[Numerator[dtR]], "  den=", Factor[Denominator[dtR]]];
  Print["    det L8: num=", Factor[Numerator[dtL]], "  den=", Factor[Denominator[dtL]]];
  Print["    det L8 零点: ", numRoots[Numerator[dtL], d], "  (d-极点: ", numRoots[Denominator[dtL], d], ")"];
  (* det L(d) == 1/det R(d+2) 数值核验 *)
  Do[
    v1 = (dtL /. d -> d0);
    v2 = 1/(dtR /. d -> d0 + 2);
    Print["    d=", d0, ": det L=", N[v1], "  1/det R(d+2)=", N[v2],
      "  一致? ", Abs[v1 - v2] < 10^-8 * Max[1, Abs[v1]]],
    {d0, {0, 5/2, 3, 4, 7/2}}];
  (* 高 dot 预测: 若 det L(ell)=0 则高 dot 目标在 ell+2 有极点 *)
  Print["    det L8 的 d-极点 (即 det R8 零点 -2): ",
    numRoots[Denominator[dtL], d]],
  {k, {{msq -> 1, s -> 3/2}, {msq -> 7/3, s -> 11/5}}}];

(* -2 / -4/3 极点残量 vs L8(d0-2): 是否 lowering-齐次? *)
Print["### [A2] -2 / -4/3 残量 r.L8(d0-2) (kin msq=1, s=3/2) ###"];
cmk = CM /. {msq -> 1, s -> 3/2}; lmk = LM /. {msq -> 1, s -> 3/2};
Do[
  {d0, rv} = pr;
  rL = Together[rv . (lmk /. d -> d0 - 2)];
  Print["  d0=", d0, "  r=", rv, "  r.L8(d0-2) = ", Factor[rL],
    "  非零(=> lowering 侧也非齐次)? ", rL =!= ConstantArray[0, 8]],
  {pr, {{-2, {-132, 0, 0, 0, 0, 0, 0, 0}},
        {-4/3, {-343, 0, 0, 0, -203/36, -161/3, 0, 0}}}}];

(* ═════════ [B] tri0 (1L 三角): det R3 / det L3 vs 高 dot 极点 {6,8,10} ═════════ *)
Print["### [B] tri0: det R3 / det L3, 高 dot 极点 {6,8,10} 检验 ###"];
(* tri0 = FIDev 预注册家族 (TRI 拓扑, 质量 m1=m2=m3=0), 运动学 M1,M2,M3 *)
topN = Topology["tri0", {M1 -> 1, M2 -> 2, M3 -> 0}];
kin0 = {M1 -> 1, M2 -> 2, M3 -> 0, m1 -> 0, m2 -> 0, m3 -> 0};
m3 = {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]};
seeds3 = Rest /@ (List @@ # & /@ m3);
t0 = AbsoluteTime[];
drR = TimeConstrained[DimensionalRecurrence[Topology["tri0"], "tri0", m3, seeds3,
      Direction -> "Raising", Method -> "Blade"], 2400, $Aborted];
If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"],
  Print["  tri0 raising FAILED"]; Quit[]];
CM3 = drR["CMatrix"] /. normD;
Print["  tri0 raising dims: ", Dimensions[CM3], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
t0 = AbsoluteTime[];
drL = TimeConstrained[DimensionalRecurrence[Topology["tri0"], "tri0", m3, seeds3,
      Direction -> "Lowering", Method -> "Blade"], 2400, $Aborted];
If[drL === $Aborted || !AssociationQ[drL] || !KeyExistsQ[drL, "CMatrix"],
  Print["  tri0 lowering FAILED"]; Quit[]];
LM3 = drL["CMatrix"] /. normD;
Print["  tri0 lowering dims: ", Dimensions[LM3], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
DumpSave["tri0_drr_v2.mx", {CM3, LM3, m3, drR, drL}];

cm3 = CM3 /. kin0; lm3 = LM3 /. kin0;
dtR3 = Together[Det[Map[Together, cm3, {2}]]];
dtL3 = Together[Det[Map[Together, lm3, {2}]]];
Print["  tri0 det R3: num=", Factor[Numerator[dtR3]], "  den=", Factor[Denominator[dtR3]]];
Print["  tri0 det L3: num=", Factor[Numerator[dtL3]], "  den=", Factor[Denominator[dtL3]]];
Print["  det R3 零点: ", numRoots[Numerator[dtR3], d], "  d-极点: ", numRoots[Denominator[dtR3], d]];
Print["  det L3 零点: ", numRoots[Numerator[dtL3], d], "  d-极点: ", numRoots[Denominator[dtL3], d]];
(* 高 dot 极点 {6,8,10} 成员测试 *)
Do[
  Print["    det L3(", d0, ")=0? ", Together[dtL3 /. d -> d0] === 0,
    "   det R3(", d0, "+2)=0? ", Together[dtR3 /. d -> d0 + 2] === 0,
    "   det R3(", d0, ")=0? ", Together[dtR3 /. d -> d0] === 0],
  {d0, {6, 8, 10, 4, 12}}];
(* 闭合: C(d+2)L(d)=I? *)
n = Length[CM3];
Id = IdentityMatrix[n];
Print["  tri0 闭合 C(d+2)L(d)-I 全零? ",
  Simplify[Together[(CM3 /. d -> d + 2) . LM3 - Id] == ConstantArray[0, {n, n}]]];
Print["  det L3(d) == 1/det R3(d+2)? ", 
  Simplify[Together[dtL3 - 1/(dtR3 /. d -> d + 2)] == 0]];

Print["DONE"];
