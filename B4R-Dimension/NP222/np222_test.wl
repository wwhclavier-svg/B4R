(* np222_test.wl — NP222 (非平面 2L3P, 7 传播子): 全套理论验证 *)
(* 2026-08-14: 用更复杂例子检验: 闭合 / detR 多项式性 / detL 无有限零点 / kappa=0 结构 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

normD = {x_Symbol /; SymbolName[x] === "d" :> d};
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    If[Length[sol] > 0, root = var /. First[sol]; If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* 非退化运动学: msq=1, s=3, s2=1 *)
kin = {s -> 3, s2 -> 1, msq -> 1};
top = Topology["NP222", kin];
fam = "NP222";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];

(* ── 1. masters 发现 (corner 约化) ── *)
Print["### [1] master discovery ###"];
corners = Select[Tuples[{0, 1}, 7], Total[#] >= 1 &];
targs = j[fam, Sequence @@ #] & /@ corners;
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, targs, "Numeric" -> kin], 7200, $Aborted];
If[res === $Aborted || !AssociationQ[res] || !KeyExistsQ[res, "Rules"],
  Print["master discovery FAILED"]; Quit[]];
masters = res["Masters"];
Print["masters: ", Length[masters], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
Print["  ", ToString[cleanName /@ masters, InputForm]];
seeds = Rest /@ (List @@ # & /@ masters);

(* ── 2. raising + lowering DRR ── *)
Print["### [2] DRR (raising + lowering) ###"];
t0 = AbsoluteTime[];
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"], Print["raising FAILED"]; Quit[]];
CM = drR["CMatrix"] /. normD;
Print["  raising dims: ", Dimensions[CM], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
DumpSave["np222_drr_raising.mx", {CM, masters, drR}];
Print["  checkpoint saved np222_drr_raising.mx"];
t0 = AbsoluteTime[];
drL = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Lowering", Method -> "Blade"], 7200, $Aborted];
If[drL === $Aborted || !AssociationQ[drL] || !KeyExistsQ[drL, "CMatrix"], Print["lowering FAILED"]; Quit[]];
LM = drL["CMatrix"] /. normD;
Print["  lowering dims: ", Dimensions[LM], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
DumpSave["np222_drr.mx", {CM, LM, masters, drR, drL}];

n = Length[masters];
If[Dimensions[CM][[1]] != n || Dimensions[LM][[1]] != n, Print["WARNING: 非方阵, 跳过分析"]; Quit[]];

(* ── 3. 闭合检查 ── *)
Print["### [3] closure C(d+2)L(d), L(d-2)C(d) ###"];
Id = IdentityMatrix[n];
P = TimeConstrained[Together[(CM /. d -> d + 2) . LM - Id], 600, $Aborted];
Q = TimeConstrained[Together[(LM /. d -> d - 2) . CM - Id], 600, $Aborted];
If[P =!= $Aborted, Print["  C(d+2)L(d)-I 全零? ", Simplify[P == ConstantArray[0, {n, n}]]]];
If[Q =!= $Aborted, Print["  L(d-2)C(d)-I 全零? ", Simplify[Q == ConstantArray[0, {n, n}]]]];
Do[
  Pn = N[(CM /. kin /. d -> d0 + 2) . (LM /. kin /. d -> d0) - Id];
  Qn = N[(LM /. kin /. d -> d0 - 2) . (CM /. kin /. d -> d0) - Id];
  Print["  d=", d0, "  ||C(d+2)L(d)-I||=", Max[Abs[Pn]], "  ||L(d-2)C(d)-I||=", Max[Abs[Qn]]],
  {d0, {6, 7, 9}}];

(* ── 4. det C / det L ── *)
Print["### [4] det C, det L (kin ", kin, ") ###"];
cm = CM /. kin; lm = LM /. kin;
dtC = TimeConstrained[Together[Det[Map[Together, cm, {2}]]], 900, $Aborted];
dtL = TimeConstrained[Together[Det[Map[Together, lm, {2}]]], 900, $Aborted];
If[dtC =!= $Aborted && dtL =!= $Aborted,
  Print["  det C: num=", Factor[Numerator[dtC]], "  den=", Factor[Denominator[dtC]]];
  Print["  det L: num=", Factor[Numerator[dtL]], "  den=", Factor[Denominator[dtL]]];
  Print["  det C 零点: ", numRoots[Numerator[dtC], d], "  d-极点: ", numRoots[Denominator[dtC], d]];
  Print["  det L 零点: ", numRoots[Numerator[dtL], d], "  d-极点: ", numRoots[Denominator[dtL], d]];
  Print["  det L(d) == 1/det C(d+2)? ",
    Simplify[Together[dtL - 1/(dtC /. d -> d + 2)] == 0]]];

(* ── 5. kappa=0 结构 ── *)
Print["### [5] kappa=0 structure ###"];
degC = Exponent[Numerator[dtC], d] - Exponent[Denominator[dtC], d];
Print["  deg(det C) = ", degC, "  (均匀标度 q = ", N[degC/n], "?)"];
big = 10.0^9;
R0 = N[(cm /. d -> big)/(big^(degC/n)), 30];
L0 = N[(lm /. d -> big)*(big^(degC/n)), 30];
Print["  det R0 = ", Det[R0], "  nullity(R0^T) = ", Length[NullSpace[Transpose[R0]]]];
Print["  det L0 = ", Det[L0], "  nullity(L0) = ", Length[NullSpace[L0]]];
Print["  L0.R0 - I max: ", Max[Abs[L0 . R0 - IdentityMatrix[n]]]];

(* --- 6. 极点-零点对应 + 吸收机制 (真正有意义的验证) --- *)
Print["### [6] pole-zero correspondence + absorption ###"];
numRoots2[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    If[Length[sol] > 0, root = var /. First[sol]; If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
(* 选代表性目标: topsector 的 dot-1/2 与若干子扇区 *)
tg6 = {
  j[fam, 2, 1, 1, 1, 1, 1, 1], j[fam, 1, 2, 1, 1, 1, 1, 1], j[fam, 1, 1, 1, 1, 1, 1, 2],
  j[fam, 3, 1, 1, 1, 1, 1, 1], j[fam, 2, 1, 2, 1, 1, 1, 1],
  j[fam, 2, 1, 1, 1, 1, 1, 0], j[fam, 2, 1, 0, 1, 1, 1, 1], j[fam, 0, 1, 1, 1, 1, 1, 2]};
res6 = TimeConstrained[BladeReduce[top, tg6, masters, "Numeric" -> kin], 5400, $Aborted];
If[res6 === $Aborted || !AssociationQ[res6] || !KeyExistsQ[res6, "Rules"],
  Print["  [6] reduction FAILED"],
  r6 = Association[res6["Rules"]];
  cmk = CM /. kin;
  detZero = numRoots2[Numerator[dtC], d];
  Print["  det C 零点: ", detZero];
  Do[
    t6 = tg6[[k]];
    expr = r6[t6];
    cvec = Table[Together[Coefficient[expr, m]], {m, masters}] /. kin /. $d -> d;
    poles = DeleteDuplicates[Flatten[numRoots2[Denominator[#], d] & /@ cvec]];
    (* 极点 vs det 零点闭包: d0 = z - 2j *)
    closure = Flatten[Table[z - 2 j, {z, detZero}, {j, 0, 3}]];
    Print["  target ", ToString[Rest[List @@ t6], InputForm], "  极点: ",
      If[poles === {}, "-", ToString[poles, InputForm]],
      "  ⊆ detC零点 2Z-闭包? ", SubsetQ[closure, poles]];
    (* 吸收: 对每个极点 d0, Res . R(d0+2) = 0? *)
    Do[
      d0 = poles[[pi]];
      rv = Together[(d - d0)*cvec] /. d -> d0;
      If[FreeQ[rv, ComplexInfinity | Indeterminate | DirectedInfinity],
        ann = Together[rv . (cmk /. d -> d0 + 2)];
        Print["    pole d0=", d0, "  ||Res . R(d0+2)|| = ", N[Max[Abs[ann]]],
          "  (吸收? ", N[Max[Abs[ann]]] < 10^-6, ")"],
        Print["    pole d0=", d0, "  高阶极点 (需更高阶残量)"]],
      {pi, Length[poles]}]],
  {k, Length[tg6]}]];

Print["DONE"];
