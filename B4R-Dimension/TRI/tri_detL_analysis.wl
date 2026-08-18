(* tri_detL_analysis.wl — TRI/tri0: det R vs det L, 高 dot 极点 {6,8,10} 归属检验 *)
(* 2026-08-14: 用户假设 — detL=0 齐次解解释高 dot 约化系数; 判据: det L(d)=1/det R(d+2) *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

normD = {x_Symbol /; SymbolName[x] === "d" :> d};
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* ═════════ [A] TRI 通用运动学 (7x7, tri_drr_close.mx, 1L 不受 SortBy bug 影响) ═════════ *)
Print["### [A] TRI generic (7x7): det R7 / det L7 ###"];
If[FileExistsQ["tri_drr_close.mx"],
  Get["tri_drr_close.mx"];   (* {Cd, Ld, masters, drR, drL} *)
  Print["  dims: ", Dimensions[Cd], " x ", Dimensions[Ld], "  masters: ", Length[masters]];
  dtR = TimeConstrained[Together[Det[Map[Together, Cd, {2}]]], 600, $Aborted];
  dtL = TimeConstrained[Together[Det[Map[Together, Ld, {2}]]], 600, $Aborted];
  If[dtR =!= $Aborted && dtL =!= $Aborted,
    Print["  det R7: num=", Factor[Numerator[dtR]], "  den=", Factor[Denominator[dtR]]];
    Print["  det L7: num=", Factor[Numerator[dtL]], "  den=", Factor[Denominator[dtL]]];
    Print["  det R7 零点: ", numRoots[Numerator[dtR], d], "  d-极点: ", numRoots[Denominator[dtR], d]];
    Print["  det L7 零点: ", numRoots[Numerator[dtL], d], "  d-极点: ", numRoots[Denominator[dtL], d]];
    Do[
      Print["    det L7(", d0, ")=0? ", Together[dtL /. d -> d0] === 0,
        "   det R7(", d0, "+2)=0? ", Together[dtR /. d -> d0 + 2] === 0,
        "   det R7(", d0, ") 有极点? ", !FreeQ[Denominator[dtR] /. d -> d0, 0] || Denominator[Together[dtR /. d -> d0]] === 0],
      {d0, {6, 8, 10, 4, 12}}];
    Print["  det L7(d) == 1/det R7(d+2)? ",
      Simplify[Together[dtL - 1/(dtR /. d -> d + 2)] == 0]]];
];

(* ═════════ [B] tri0 运动学 (M1=1, M2=2, M3=0, 质量 0): 7-corner 基 ═════════ *)
Print["### [B] tri0 kinematics: masters discovery + DRR ###"];
RegisterAllFamilies[];
num0 = {m1 -> 0, m2 -> 0, m3 -> 0, M1 -> 1, M2 -> 2, M3 -> 0};
top0 = Topology["TRI", num0];
corners = Select[Tuples[{0,1},3], Total[#] >= 1 &];
targs = "j"["TRI", Sequence @@ #] & /@ corners;
res0 = TimeConstrained[BladeReduce[top0, targs, "Numeric" -> num0], 1800, $Aborted];
If[res0 === $Aborted || !AssociationQ[res0] || !KeyExistsQ[res0, "Rules"],
  Print["  tri0 master discovery FAILED"]; Quit[]];
mast0 = res0["Masters"];
Print["  tri0 masters (", Length[mast0], "): ", ToString /@ mast0];
seeds0 = Rest /@ (List @@ # & /@ mast0);
t0 = AbsoluteTime[];
drR0 = TimeConstrained[DimensionalRecurrence[top0, "TRI", mast0, seeds0, Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
If[drR0 === $Aborted || !AssociationQ[drR0] || !KeyExistsQ[drR0, "RaisingDRRMatrix"], Print["  tri0 raising FAILED"]; Quit[]];
CM0 = drR0["RaisingDRRMatrix"] /. normD;
Print["  tri0 raising dims: ", Dimensions[CM0], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
t0 = AbsoluteTime[];
drL0 = TimeConstrained[DimensionalRecurrence[top0, "TRI", mast0, seeds0, Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
If[drL0 === $Aborted || !AssociationQ[drL0] || !KeyExistsQ[drL0, "LoweringDRRMatrix"], Print["  tri0 lowering FAILED"]; Quit[]];
LM0 = drL0["LoweringDRRMatrix"] /. normD;
Print["  tri0 lowering dims: ", Dimensions[LM0], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
If[Length[CM0] == Length[LM0] && Length[CM0] == Length[mast0],
  cm0 = CM0 /. num0; lm0 = LM0 /. num0;
  dtR0 = TimeConstrained[Together[Det[Map[Together, cm0, {2}]]], 600, $Aborted];
  dtL0 = TimeConstrained[Together[Det[Map[Together, lm0, {2}]]], 600, $Aborted];
  If[dtR0 =!= $Aborted && dtL0 =!= $Aborted,
    Print["  tri0 det R: num=", Factor[Numerator[dtR0]], "  den=", Factor[Denominator[dtR0]]];
    Print["  tri0 det L: num=", Factor[Numerator[dtL0]], "  den=", Factor[Denominator[dtL0]]];
    Print["  det R 零点: ", numRoots[Numerator[dtR0], d], "  d-极点: ", numRoots[Denominator[dtR0], d]];
    Print["  det L 零点: ", numRoots[Numerator[dtL0], d], "  d-极点: ", numRoots[Denominator[dtL0], d]];
    Do[
      Print["    det L(", d0, ")=0? ", Together[dtL0 /. d -> d0] === 0,
        "   det R(", d0, "+2)=0? ", Together[dtR0 /. d -> d0 + 2] === 0,
        "   det R(", d0, ") 有极点? ", Denominator[Together[dtR0 /. d -> d0]] === 0],
      {d0, {6, 8, 10, 4, 12}}];
    Print["  tri0 det L(d) == 1/det R(d+2)? ",
      Simplify[Together[dtL0 - 1/(dtR0 /. d -> d + 2)] == 0]]];
  DumpSave["tri0_drr7.mx", {CM0, LM0, mast0, drR0, drL0}];
  Print["  saved tri0_drr7.mx"];
];

Print["DONE"];
