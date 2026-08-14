(* sr212_scan_highdotrank.wl — dot 与 rank 同时较高: 新 d-极点? + 无穷远 (kappa=1/d) 结构 *)
(* 2026-08-14: 用户问题 (1)(2) — 高 dot 高 rank 区域 + detR/detL 在 kappa=0 的零点 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

(* --- 目标生成: dot 3,4 x rank 3..6 (代表性配置) --- *)
targets = {};
(* dot=3: (n1-1)+(n3-1)+(n5-1)=3 *)
Do[
  Do[AppendTo[targets, j[fam, 4, -a, 1, -(r - a), 1]], {a, 0, r}];
  Do[AppendTo[targets, j[fam, 3, -a, 2, -(r - a), 1]], {a, 0, r}];
  Do[AppendTo[targets, j[fam, 2, -a, 2, -(r - a), 2]], {a, 0, r}],
  {r, 3, 6}];
(* dot=4 *)
Do[
  Do[AppendTo[targets, j[fam, 5, -a, 1, -(r - a), 1]], {a, 0, r}];
  Do[AppendTo[targets, j[fam, 3, -a, 2, -(r - a), 2]], {a, 0, r}],
  {r, 3, 5}];
targets = DeleteDuplicates[targets];
Print["Targets: ", Length[targets]];

t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[Topology["SR212m3", kinH], targets, masters, "Numeric" -> kinH], 7200, $Aborted];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"], Print["Failed: ", res]; Quit[]];
rulesA = Association[res["Rules"]];
effM = res["Masters"];
Print["Effective masters: ", Length[effM], "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
DumpSave["sr212_3m_highdotrank.mx", {rulesA, masters, targets, effM}];

(* --- 分析: d-极点 (含重数) + 无穷远次数 (kappa=1/d 极点阶) --- *)
poleMult[c_, d0_] := Module[{tc}, tc = Together[c];
  If[tc === 0, 0, Max[0, Exponent[Denominator[tc], (d - d0) /. d0 -> d0]]]];
infOrder[c_] := Module[{tc}, tc = Together[c];
  If[tc === 0, -Infinity, Exponent[Numerator[tc], d] - Exponent[Denominator[tc], d]]];

Print["### d-极点 + 无穷远次数 (8-basis, kin msq=1, s=3/2) ###"];
Print["| target | dot | rank | N=3+dot-rank | d极点(重数) | 每系数无穷远次数 (预测 |nu|-|nu_i|) | 新极点? |"];
newPoles = {};
Do[
  t = tg;
  idx = Rest[List @@ t];
  dot = (idx[[1]] - 1) + (idx[[3]] - 1) + (idx[[5]] - 1);
  rank = Abs[idx[[2]]] + Abs[idx[[4]]];
  Nv = 3 + dot - rank;
  expr = rulesA[t];
  c8 = Table[Together[Coefficient[expr, m]], {m, masters}] /. kinH /. $d -> d;
  poles = DeleteDuplicates[Flatten[numRoots[Denominator[#], d] & /@ c8]];
  (* 重数 *)
  pm = {p, Max[Table[Exponent[Denominator[Together[c]], (d - p)], {c, c8}]]} & /@ poles;
  (* 无穷远次数 per nonzero coeff *)
  infs = Table[{pos, infOrder[c8[[pos]]]}, {pos, 8}];
  infs = Select[infs, #[[2]] =!= -Infinity &];
  pred = Abs[idx[[1]]] + Abs[idx[[2]]] + Abs[idx[[3]]] + Abs[idx[[4]]] + Abs[idx[[5]]] - 2;
  (* 已知极点集 (S 的 2Z-移位闭包内已观测): {0, 2/3, -2/3, -4/3, -2} *)
  known = {0, 2/3, -2/3, -4/3, -2};
  np = Select[poles, !MemberQ[known, #] &];
  If[Length[np] > 0, AppendTo[newPoles, {idx, dot, rank, Nv, pm, np}]];
  Print["| ", ToString[idx, InputForm], " | ", dot, " | ", rank, " | ", Nv, " | ",
    If[poles === {}, "-", ToString[pm, InputForm]], " | ",
    ToString[infs, InputForm], " (pred ", pred, ") | ",
    If[np === {}, "无", ToString[np, InputForm]], " |"],
  {tg, targets}];

Print["\n### 新极点汇总 (不在已知 {0, 2/3, -2/3, -4/3, -2} 中) ###"];
If[newPoles === {}, Print["  无新极点"], 
  Do[Print["  ", newPoles[[k]]], {k, Length[newPoles]}]];

(* --- det R8 / det L8 的 kappa=1/d 结构 (deg 16) --- *)
Print["### kappa=1/d 无穷远结构 ###"];
Get["sr212m3_drr8_v2.mx"];
cmk = CM /. kinH;
dtR = TimeConstrained[Together[Det[Map[Together, cmk, {2}]]], 900, $Aborted];
If[dtR =!= $Aborted,
  degR = Exponent[Numerator[dtR], d] - Exponent[Denominator[dtR], d];
  Print["  det R8 ~ d^", degR, "  =>  det L8 ~ d^-", degR, "  (kappa=0 处 det L8 零点阶 ", degR, ")"];
  Print["  det R8 前导系数 (d->inf): ", Limit[dtR/d^degR, d -> Infinity]]];

Print["DONE"];
