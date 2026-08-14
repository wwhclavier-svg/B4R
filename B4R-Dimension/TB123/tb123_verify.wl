(* tb123_verify.wl — 独立复核 TB123-Test-Record.md 的所有量化声明 *)
(* 只读 tb123_poles2.mx 与 tb123_drr.mx, 不重跑 Blade *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

Print["================================================================"];
Print["TB123 复核: 加载数据文件"];
Print["================================================================"];
If[!FileExistsQ["tb123_poles2.mx"], Print["MISSING tb123_poles2.mx"]; Quit[]];
If[!FileExistsQ["tb123_drr.mx"], Print["MISSING tb123_drr.mx"]; Quit[]];
Get["tb123_poles2.mx"];   (* targets, masters, rules, poleTable2 *)
Get["tb123_drr.mx"];      (* CM, masters, effR, drR *)
Print["#targets       = ", Length[targets]];
Print["#userMasters   = ", Length[masters]];
Print["#effMasters    = ", Length[effR]];
Print["CM dims        = ", Dimensions[CM], "  (记录声称 22x22 方阵)"];

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

dPoles[expr_] := Module[{ap, den, fl, roots, fac, sol},
  ap = Together[expr /. normD];
  den = Denominator[ap];
  If[den === 1, Return[{}]];
  fl = FactorList[den];
  roots = {};
  Do[fac = fl[[i, 1]];
    If[!FreeQ[fac, d] && PolynomialQ[fac, d],
      sol = Quiet[Solve[fac == 0, d]];
      Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

poleOrder[expr_, d0_] := Module[{sd},
  sd = Quiet[Series[expr /. normD, {d, d0, 4}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];

Print["\n================================================================"];
Print["[1] 实际 d 极点表 (独立重算 vs 记录 §1)"];
Print["================================================================"];
recordTable = {
  {1,1,1,1,1,1,0} -> {4}, {2,1,1,1,1,1,0} -> {4,6}, {1,2,1,1,1,1,0} -> {4},
  {1,1,2,1,1,1,0} -> {4,6}, {1,1,1,2,1,1,0} -> {4,6}, {1,1,1,1,2,1,0} -> {4,6},
  {1,1,1,1,1,2,0} -> {4,6}, {2,2,1,1,1,1,0} -> {4,6}, {2,1,2,1,1,1,0} -> {4,6},
  {1,1,1,1,2,2,0} -> {4,6,8}, {1,1,1,1,1,1,-1} -> {3,4}, {1,1,1,1,1,1,-2} -> {2,4},
  {2,1,1,1,1,1,-1} -> {3,4,6}, {1,1,1,1,1,2,-1} -> {4,6}, {2,2,1,1,1,1,-1} -> {4,6}};
allOK1 = True;
Do[target = targets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Print[ToString[target], "  NO RULE!"]; allOK1 = False; Continue[]];
  expr = rule[[1, 2]];
  poles = dPoles[expr];
  degD = Exponent[Numerator[Together[expr /. normD]], d];
  (* 记录表中对应行 *)
  nu = Rest[List @@ target];
  rec = nu /. recordTable;
  (* poleTable2 中存的值 *)
  p2 = poleTable2[[k, 2]];
  matchRec = Sort[poles] === Sort[rec];
  matchP2 = Sort[poles] === Sort[p2];
  If[!matchRec || !matchP2, allOK1 = False];
  (* corner 二阶检验 *)
  extra = "";
  If[nu === {1,1,1,1,1,1,0}, extra = "  corner pole-order@4=" <> ToString[poleOrder[expr, 4]]];
  Print[ToString[target], "  poles=", poles, "  degD=", degD,
    "  | record=", rec, " ", If[matchRec, "OK", "MISMATCH"],
    "  | poleTable2=", p2, " ", If[matchP2, "OK", "MISMATCH"], extra],
  {k, Length[targets]}];
Print["[1] 结果: ", If[allOK1, "全部 15 目标与记录 §1 一致", "存在不一致!"]];

(* 结构规律: 全部含 4 *)
allContain4 = AllTrue[poleTable2, (#[[2]] =!= "NO RULE" && MemberQ[#[[2]], 4]) &];
Print["全部目标极点含 {4}: ", allContain4];

Print["\n================================================================"];
Print["[2] 运动学因子与 d 因子分离性检查 (记录 §1 最后一条)"];
Print["================================================================"];
sepOK = True; sepN = 0; sepBad = {};
Do[target = targets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Continue[]];
  expr = rule[[1, 2]];
  ap = Together[expr /. normD];
  den = Denominator[ap];
  fl = DeleteCases[FactorList[den][[All, 1]], 1];
  Do[fac = fl[[i]];
    If[FreeQ[fac, d] || FreeQ[fac, s | s1 | s2], Continue[]];
    sepOK = False; AppendTo[sepBad, {target, fac}],
    {i, Length[fl]}],
  {k, Length[targets]}];
Print["所有分母因子要么纯 d、要么纯运动学: ", sepOK];
If[!sepOK, Print["反例: ", sepBad]];

Print["\n================================================================"];
Print["[3] 奇点集 S (记录 §3)"];
Print["================================================================"];
CMd = CM /. normD;
numRoots[poly_, var_] := Module[{fl, roots, fac, sol},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
detRnum = Together[Det[CMd] /. kinNum];
Sdet = numRoots[Numerator[detRnum], d];
SdetDen = numRoots[Denominator[detRnum], d];
elemPoles = {};
Do[Do[el = CMd[[i, j]] /. kinNum;
    If[el === 0, Continue[]];
    elemPoles = DeleteDuplicates[Join[elemPoles, numRoots[Denominator[Together[el]], d]]],
    {j, Length[CMd[[i]]]}], {i, Length[CMd]}];
Sfull = DeleteDuplicates[Join[Sdet, SdetDen, elemPoles]];
Print["det R 零点(分子):  ", Sdet, "   (记录: {8/3, 3, 10/3, 4, 5})"];
Print["det R 极点(分母):  ", SdetDen];
Print["R 元素 d-极点:     ", Sort[elemPoles], "   (记录: {4, 6})"];
Print["S(全集):           ", Sort[Sfull], "   (记录: {8/3, 3, 10/3, 4, 5, 6})"];
Print["[3] 结果: S = ", Sort[Sfull] === Sort[{8/3, 3, 10/3, 4, 5, 6}]];
(* 检查 6 是否在 det 中消去: 6 是元素极点但不是 det 零点 *)
Print["6 是 R 元素极点: ", MemberQ[elemPoles, 6], ";  6 是 detR 零点: ", MemberQ[Sdet, 6]];

Print["\n================================================================"];
Print["[4] 候选集: 单向 vs 双向 (记录 §4)"];
Print["================================================================"];
depth[nu_] := Max[Total[Max[#, 0] & /@ nu], 1];
cand1[nu_] := Module[{dep = depth[nu], ps = {}},
  Do[Do[AppendTo[ps, s0 - 2 k], {k, 0, dep}], {s0, Sfull}];
  DeleteDuplicates[ps]];
cand2[nu_] := Module[{dep = depth[nu], ps = {}},
  Do[Do[AppendTo[ps, s0 + 2 k]; AppendTo[ps, s0 - 2 k], {k, 0, dep}], {s0, Sfull}];
  DeleteDuplicates[ps]];
miss1 = {}; miss2 = {};
Do[target = targets[[k]];
  act = poleTable2[[k, 2]];
  If[act === "NO RULE", Continue[]];
  nu = Rest[List @@ target];
  m1 = Complement[act, cand1[nu]];
  m2 = Complement[act, cand2[nu]];
  If[m1 =!= {}, AppendTo[miss1, {target, m1}]];
  If[m2 =!= {}, AppendTo[miss2, {target, m2}]],
  {k, Length[targets]}];
Print["单向 {s0 - 2k}: 漏掉 ", Length[miss1], " 个目标: ", miss1];
Print["双向 {s0 +/- 2k}: 漏掉 ", Length[miss2], " 个目标: ", miss2];
ok4 = Length[miss1] === 1 && miss1[[1, 2]] === {8} &&
      Take[Rest[List @@ miss1[[1, 1]]], 6] === {1, 1, 1, 1, 2, 2} && Length[miss2] === 0;
Print["[4] 结果: 单向 14/15 且仅漏 {8}, 双向 15/15: ", ok4];

Print["\n================================================================"];
Print["[5] Laurent 吸收检验 (记录 §5)"];
Print["================================================================"];
(* 精确平行判定: 更严格 — v=0 分量必须 res=0, v!=0 分量比例全等 *)
ParQExact[r_, v_] := Module[{ratios, zeroOK},
  If[Length[r] != Length[v], Return[False]];
  zeroOK = And @@ Table[If[v[[j]] == 0, r[[j]] === 0, True], {j, Length[v]}];
  If[!zeroOK, Return[False]];
  ratios = DeleteCases[Table[If[v[[j]] == 0, Nothing, Together[r[[j]]/v[[j]]]], {j, Length[v]}], 0];
  Length[ratios] > 0 && Length[DeleteDuplicates[ratios]] == 1];

ResidueVector[target_, d0_] := Module[{rule, expr, coeffs},
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Return[$Failed]];
  expr = rule[[1, 2]];
  coeffs = Coefficient[expr, #] & /@ effR;
  Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}]];

checkRow[target_, d0_] := Module[{rv, sp, M, nullsp, cls, abs},
  rv = ResidueVector[target, d0];
  If[rv === $Failed, Return[{"NO RULE", "", "", ""}]];
  If[AllTrue[rv, # === 0 &], Return[{"zero-residue", "", "", ""}]];
  sp = d0 + 2;
  cls = Which[MemberQ[Sdet, sp], "detR-zero",
              MemberQ[elemPoles, sp], "R-pole(=L-zero)",
              True, "regular"];
  M = Which[
    MemberQ[Sdet, sp], (CMd /. d -> sp),
    MemberQ[elemPoles, sp], Quiet[Limit[(d - sp)*CMd, d -> sp]],
    True, (CMd /. d -> sp)];
  (* 精确求值 *)
  Mx = M /. kinNum;
  If[!FreeQ[Mx, Indeterminate | DirectedInfinity] || !MatrixQ[Mx],
    Mx = N[M /. kinNum]];
  nullsp = Quiet[NullSpace[Transpose[Mx]]];
  If[Length[nullsp] == 0, Return[{"regular-invertible", sp, cls, 0}]];
  abs = False;
  Do[If[ParQExact[rv, nullsp[[i]]], abs = True], {i, Length[nullsp]}];
  {If[abs, "ABSORBED", "NOT-absorbed"], sp, cls, Length[nullsp]}];

recordAbs = {{4, 6, "R-pole(=L-zero)", 19, "NOT-absorbed"},
             {6, 8, "regular", 1, "NOT-absorbed"},
             {8, 10, "regular", 0, "propagates"},
             {2, 4, "detR-zero", 1, "NOT-absorbed"},
             {3, 5, "detR-zero", 3, "NOT-absorbed"}};
Do[target = targets[[k]];
  act = poleTable2[[k, 2]];
  If[act === "NO RULE", Continue[]];
  Do[d0 = act[[j]];
    If[!NumericQ[d0], Continue[]];
    r = checkRow[target, d0];
    (* 结果标签归一: "regular-invertible"(nullity=0) 与记录 "propagates" 同义 *)
    rlab = If[r[[1]] === "regular-invertible", "propagates", r[[1]]];
    (* 记录表核对该 d0 *)
    rec = Select[recordAbs, #[[1]] === d0 &];
    ifRec = If[Length[rec] > 0,
      " | record: sp=" <> ToString[rec[[1, 2]]] <> " cls=" <> rec[[1, 3]] <>
        " nullity=" <> ToString[rec[[1, 4]]] <> " " <> rec[[1, 5]] <>
        If[rec[[1, 4]] === r[[4]] && rec[[1, 5]] === rlab, " OK", " DIFF"], ""];
    Print[ToString[target], "  d0=", d0, "  -> ", rlab, " sp=", r[[2]],
      " [" <> r[[3]] <> "] nullity=", r[[4]], ifRec],
    {j, Length[act]}],
  {k, Length[targets]}];

Print["\n[5] 复核: 逐极点分类/核维/吸收判定见上; 与记录 §5 表逐行比对。"];
Print["================================================================"];
Print["复核结束"];
