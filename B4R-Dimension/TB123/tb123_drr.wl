(* tb123_drr.wl — TB123 raising DRR + det R 零点 + 候选集对照 *)
(* 依赖: tb123_poles.mx (由 tb123_poles.wl 生成) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "TB123";
top = Topology["TB123"];
If[!FileExistsQ["tb123_poles.mx"], Print["NO tb123_poles.mx"]; Quit[]];
Get["tb123_poles.mx"];
Print["loaded: #targets=", Length[targets], " #masters=", Length[masters]];

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
seeds = Rest /@ (List @@ # & /@ masters);

(* [1] Raising DRR *)
Print["### [1] Raising DRR ###"];
t0 = AbsoluteTime[];
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds,
      Direction -> "Raising", Method -> "Blade"], 5400, $Aborted];
If[drR === $Aborted, Print["RAISING TIMEOUT"]; Quit[]];
If[!AssociationQ[drR] || !KeyExistsQ[drR, "CMatrix"], Print["RAISING FAILED: ", drR]; Quit[]];
CM = drR["CMatrix"] /. normD;
effR = drR["BladeMasters"];
Print["  dims: ", Dimensions[CM], "  BladeMasters: ", Length[effR],
      "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
(* 若非方阵 (用户基不完备, Blade 回退 maximal-cut): 用 effMasters 重建 *)
If[Dimensions[CM][[1]] != Dimensions[CM][[2]],
  Print["  NON-SQUARE: rebuilding with effMasters (", Length[effR], ")..."];
  seeds2 = Rest /@ (List @@ # & /@ effR);
  t0 = AbsoluteTime[];
  drR2 = TimeConstrained[DimensionalRecurrence[top, fam, effR, seeds2,
        Direction -> "Raising", Method -> "Blade"], 5400, $Aborted];
  If[drR2 === $Aborted, Print["RAISING REBUILD TIMEOUT"]; Quit[]];
  If[!AssociationQ[drR2] || !KeyExistsQ[drR2, "CMatrix"],
    Print["REBUILD FAILED: ", drR2]; Quit[]];
  CM = drR2["CMatrix"] /. normD;
  effR = drR2["BladeMasters"];
  Print["  rebuilt dims: ", Dimensions[CM], "  BladeMasters: ", Length[effR],
        "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
];
DumpSave["tb123_drr.mx", {CM, masters, effR, drR}];

(* [2] det R 零点 S — 运动学数值化 (generic 点 s=3,s1=2,s2=4) 后提取 d 因子 *)
Print["### [2] det R zeros ###"];
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
detR = Det[CM];
detRnum = Together[detR /. kinNum];
Print["  detR (numeric kin): d-degree=", Exponent[detRnum, d],
      "  contains d: ", !FreeQ[detRnum, d]];
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
Sset = numRoots[Numerator[detRnum], d];
SsetDen = numRoots[Denominator[detRnum], d];
Print["  S (det R zeros, num): ", Sset];
Print["  S (det R poles, den): ", SsetDen];

(* [3] 候选集 P(nu) = {s0 - 2k | s0 in S, k=0..depth} *)
(* 用修正后的实际极点数据 tb123_poles2.mx (含 poleTable2) *)
If[FileExistsQ["tb123_poles2.mx"], Get["tb123_poles2.mx"]; poleTable = poleTable2,
  Get["tb123_poles.mx"]];
Sfull = DeleteDuplicates[Join[Sset, SsetDen]];
depth[nu_] := Max[Total[Max[#,0]& /@ nu], 1];
candPoles[nu_] := Module[{dep = depth[nu], ps = {}},
  Do[Do[AppendTo[ps, s0 - 2 k], {k, 0, dep}], {s0, Sfull}];
  DeleteDuplicates[ps]];
Print["### [3] Candidate vs Actual poles ###"];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  nu = Rest[List @@ target];
  cand = candPoles[nu];
  Print[ToString[target], "\n    actual=", act, "\n    cand  =", cand,
        "\n    actual ⊆ cand: ", Complement[act, cand] === {}],
  {k, Length[targets]}];

(* [4] 吸收检查: 对实际极点的残量 ∥ ker R(d0+2)^T *)
Print["### [4] Absorption check ###"];
CheckAbsorb[target_, d0_] := Module[{rule, expr, coeffs, resvec, ker, nullsp, eb},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return["NO RULE"]];
  expr = rule[[1, 2]];
  (* 残量向量: 在 effR (CM 列基) 上展开; extra masters 系数自动为 0 *)
  coeffs = Coefficient[expr, #] & /@ effR;
  (* 残量向量 = 每 master 系数在 d0 的留数 *)
  resvec = Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}];
  If[AllTrue[resvec, # === 0 &], Return["zero residue"]];
  If[!NumericQ[d0 + 2], Return["non-numeric shift"]];
  (* R(d0+2)^T 的核 *)
  Rv = CM /. d -> (d0 + 2);
  nullsp = NullSpace[Transpose[Rv]];
  If[Length[nullsp] == 0, Return["R invertible at d0+2"]];
  (* 检查 resvec 是否 ∥ 某个核向量 *)
  Do[v = nullsp[[i]];
    If[Length[resvec] != Length[v], Continue[]];
    (* 逐分量比例 *)
    ratios = DeleteCases[Table[If[v[[j]] == 0, If[resvec[[j]] == 0, Nothing, Indeterminate],
       resvec[[j]]/v[[j]]], {j, Length[v]}], Indeterminate];
    If[Length[ratios] > 0 && Length[DeleteDuplicates[ratios, Abs[#1-#2] < 10^-6 &]] == 1,
      Return[{"ABSORBED", resvec, v}]],
    {i, Length[nullsp]}];
  Return[{"NOT absorbed", resvec, "nullity=", Length[nullsp]}]];
Do[target = targets[[k]];
  act = poleTable[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    Print[ToString[target], "  d0=", d0, "  -> ", CheckAbsorb[target, d0]],
    {j, Length[act]}],
  {k, Length[targets]}];
