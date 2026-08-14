(* sr212m3_absorb_v2.wl — 补充分析: 8-basis 零向量 + 吸收 + 数值闭合 (读 v2 .mx) *)
(* 2026-08-14: 主脚本 [6][7] 节因多字节注释语法问题未执行, 此处单独重跑 *)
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
kinH = {msq -> 1, s -> 3/2};
normD = {x_Symbol /; SymbolName[x] === "d" :> d};

Get["sr212m3_drr8_v2.mx"];     (* {CM, masters, effR, drR} *)
Get["sr212m3_lowering_v2.mx"]; (* {LM, masters, effL, drL} *)
Print["CM dims: ", Dimensions[CM], "  LM dims: ", Dimensions[LM]];

numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* --- [A] 数值闭合核验 (代入运动学) --- *)
Print["### [A] numeric closure at kin {7/3,11/5} and {1,3/2} ###"];
Id8 = IdentityMatrix[8];
Do[
  kin = k;
  cmk = CM /. kin; lmk = LM /. kin;
  Do[
    Pn = N[(cmk /. d -> d0 + 2) . (lmk /. d -> d0) - Id8];
    Qn = N[(lmk /. d -> d0 - 2) . (cmk /. d -> d0) - Id8];
    Print["  kin ", kin, "  d=", d0, "  ||C(d+2)L(d)-I||=", Max[Abs[Pn]],
      "  ||L(d-2)C(d)-I||=", Max[Abs[Qn]]],
    {d0, {5, 6, 7, 11/2, 9/2}}],
  {k, {{msq -> 7/3, s -> 11/5}, {msq -> 1, s -> 3/2}}}];

(* --- [B] left null vectors ker R8 (dstar) --- *)
Print["### [B] left null vectors ker R8(d*)^T ###"];
Do[
  kin = k; cmk = CM /. kin;
  Do[
    R0 = Together[cmk /. d -> dstar];
    If[!MatrixQ[R0, NumericQ], R0 = N[R0, 40]];
    nul = NullSpace[Transpose[R0]];
    Print["  kin ", kin, "  d*=", dstar, "  nullity=", Length[nul],
      If[nul === {}, "", "  w=" <> ToString[Quiet[Rationalize[First[nul], 0]]]]],
    {dstar, {2, 4/3, 8/3, 3, 10/3, 0, 2/3}}],
  {k, {{msq -> 7/3, s -> 11/5}, {msq -> 1, s -> 3/2}}}];

(* --- [C] absorption: residues vs ker R8(d0+2) --- *)
Print["### [C] absorption at kin {1,3/2} ###"];
Get["sr212_3m_highrank.mx"];  (* {rulesA, masters, targets, effM} *)
hr = rulesA; Clear[rulesA, mast, targets];
cmk = CM /. kinH;
coeff8[nu_List] := Module[{tgt = j[fam, Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[8, pos]]];
  If[!KeyExistsQ[hr, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[hr[tgt], m]], {m, masters}] /. kinH /. $d -> d
];
leadResidue[cvec_, d0_] := Module[{m, r},
  m = 1; r = cvec;
  While[m <= 3,
    r = Together[(d - d0)^m cvec] /. d -> d0;
    If[FreeQ[r, ComplexInfinity | Indeterminate | DirectedInfinity] && !AnyTrue[Flatten[r], Not[NumericQ[#]] &],
      Return[{m, r}], m++]];
  {m, r}
];
poleTargets = {
  {1,-3,1,0,1}, {1,0,1,-3,1}, {1,-2,1,-1,1}, {1,-1,1,-2,1},
  {1,-5,1,0,1}, {1,-4,1,-1,1}, {1,-3,1,-2,1},
  {1,-6,1,0,1}, {1,-5,1,-1,1}, {1,-4,1,-2,1}, {1,-3,1,-3,1}};
Do[
  nu = pt;
  c8 = coeff8[nu];
  If[!VectorQ[c8] || !FreeQ[c8, msq | s], Print["  ", nu, "  MISSING/符号 - skip"]; Continue[]];
  pol = DeleteDuplicates[Flatten[numRoots[Denominator[Together[#]], d] & /@ c8]];
  Print["  target ", nu, "  极点: ", pol];
  Do[
    {ord, rv} = leadResidue[c8, d0];
    R0 = Together[cmk /. d -> d0 + 2];
    ann = Together[rv . R0];   (* 左乘: r . R(d0+2) = 0 为吸收条件 *)
    numVal = N[ann /. d -> d0 + 2];
    ok = FreeQ[numVal, ComplexInfinity | Indeterminate | DirectedInfinity] && Max[Abs[numVal]] < 10^-6;
    Print["    pole d0=", d0, "  order=", ord, "  residue=",
      ToString[Quiet[Rationalize[rv, 0]]], "   r.R8(d0+2)=",
      If[ok, "0 (absorbed)", ToString[numVal]]],
    {d0, pol}],
  {pt, poleTargets}];

(* --- [B2] d=3 null vector via perturbation (avoid 0/0 entries) --- *)
Print["### [B2] ker R8(3+eps)^T (perturbation) ###"];
Do[
  kin = k; cmk = CM /. kin;
  Do[
    R0 = N[cmk /. d -> dstar + 10.0^(-12), 40];
    nul = NullSpace[Transpose[R0]];
    Print["  kin ", kin, "  d*=", dstar, "  nullity=", Length[nul],
      If[nul === {}, "", "  w=" <> ToString[Quiet[Rationalize[First[nul], 0]]]]],
    {dstar, {3}}],
  {k, {{msq -> 7/3, s -> 11/5}, {msq -> 1, s -> 3/2}}}];

(* --- [D] R8 代表性行 (因子化, 记录用) --- *)Print["### [D] R8 rows (factorized, kin {1,3/2}) ###"];
cmk2 = CM /. kinH;
Do[
  Print["  R8 row ", r, ": ", MatrixForm[Factor[cmk2[[r]]]]],
  {r, {1, 2, 3, 5, 7, 8}}];

Print["DONE"];
