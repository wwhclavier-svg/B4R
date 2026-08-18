(* vc111_detL_analysis.wl — VC111 (2L 真空): det C 有 d-极点 {0,1}? det L 零点 {-2,-1}? *)
(* 2026-08-14: 用户假设的反例检验 — det L 有零点的族上, 机制是否活跃 *)
(* 旧记录: det C(d) = -192/((d-1)d^7) (m=1) — 若成立则 det L(d) = (d+1)(d+2)^7/192 有零点 {-1,-2} *)
Off[General::shdw];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

normD = {x_Symbol /; SymbolName[x] === "d" :> d};
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

num = {m1 -> 1, m2 -> 2, m3 -> 3};   (* 不等质量: 4-master 基非简并 (等质量 m1=m2=m3 下 3 个 product 简并为 T^2, det C=0) *)
top = Topology["VC111", num];
fam = "VC111";
cleanName[m_ /; Head[m] === "j"] := "j"[fam, Sequence @@ Drop[List @@ m, 1]];
(* 4 真 master 基 (status §8.2): 3 product + sunset *)
masters = {"j"[fam,0,1,1], "j"[fam,1,0,1], "j"[fam,1,1,0], "j"[fam,1,1,1]};
seeds = Rest /@ (List @@ # & /@ masters);

t0 = AbsoluteTime[];
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "RaisingDRRMatrix"], Print["raising FAILED"]; Quit[]];
CM = drR["RaisingDRRMatrix"] /. normD;
effR = drR["BladeMasters"];
Print["raising dims: ", Dimensions[CM], "  BladeMasters: ", Length[effR], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
If[Length[effR] != 4, Print["WARNING: fallback to ", Length[effR], " masters"]];

t0 = AbsoluteTime[];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
If[drL === $Aborted || !AssociationQ[drL] || !KeyExistsQ[drL, "LoweringDRRMatrix"], Print["lowering FAILED"]; Quit[]];
LM = drL["LoweringDRRMatrix"] /. normD;
Print["lowering dims: ", Dimensions[LM], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];

cm = CM /. num; lm = LM /. num;
dtC = TimeConstrained[Together[Det[Map[Together, cm, {2}]]], 600, $Aborted];
dtL = TimeConstrained[Together[Det[Map[Together, lm, {2}]]], 600, $Aborted];
If[dtC =!= $Aborted && dtL =!= $Aborted,
  Print["det C: num=", Factor[Numerator[dtC]], "  den=", Factor[Denominator[dtC]]];
  Print["det L: num=", Factor[Numerator[dtL]], "  den=", Factor[Denominator[dtL]]];
  Print["det C 零点: ", numRoots[Numerator[dtC], d], "  d-极点: ", numRoots[Denominator[dtC], d]];
  Print["det L 零点: ", numRoots[Numerator[dtL], d], "  d-极点: ", numRoots[Denominator[dtL], d]];
  Do[
    Print["  det L(", d0, ")=0? ", Together[dtL /. d -> d0] === 0,
      "   det L 零点预言高 dot 极点 at d0+2 = ", d0 + 2],
    {d0, {-2, -1, 0, 1}}];
  Print["det L(d) == 1/det C(d+2)? ", Simplify[Together[dtL - 1/(dtC /. d -> d + 2)] == 0]];
  n = Length[masters];
  Print["closure C(d+2)L(d)-I 全零? ",
    Simplify[Together[(cm /. d -> d + 2) . lm - IdentityMatrix[n]] == ConstantArray[0, {n, n}]]];
];
DumpSave["vc111_drr_v2.mx", {CM, LM, masters, drR, drL}];
Print["saved vc111_drr_v2.mx"];
Print["DONE"];
