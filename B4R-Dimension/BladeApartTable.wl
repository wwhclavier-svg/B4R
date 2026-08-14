(* ::Package:: *)
(* BladeApartTable.wl — 约化系数的部分分式分解与极点表格 *)
(*
  对每个 (目标积分, 主积分) 的约化系数 c(d) 做 Apart[d], 提取:
    - 分母因子 (Factor 后的不可约因子)
    - d 极点 (den==0 对 $d 的解)
    - 运动学极点 (其余变量)
  输出 Markdown 表格。
  案例: tri0-s3=0 (数值), VC111-123 (数值), bubEqual (符号运动学, 对照)
  运行: wolframscript -script BladeApartTable.wl
*)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* 系数分解: c -> {Apart, 分母因子, d极点, 运动学因子(分母), 分子因子, d零点, 运动学零点(分子)} *)
analyzeCoeff[c_, dvar_] := Module[
  {tc, ap, den, facs, dPoles, kinFactors, num, numFacs, dZeros, kinZeros},
  tc = Together[c];
  ap = Apart[tc, dvar];
  den = Denominator[tc];
  facs = If[den === 1, {},
    DeleteCases[FactorList[den][[All, 1]], _?NumericQ]];
  dPoles = If[den === 1, {},
    With[{r = dvar /. Solve[den == 0, dvar]},
      If[r === dvar, {}, DeleteDuplicates[r]]]];
  kinFactors = If[den === 1, {}, Select[facs, FreeQ[#, dvar] &]];
  num = Numerator[tc];
  numFacs = If[FreeQ[num, dvar], {},
    DeleteCases[FactorList[num][[All, 1]], _?NumericQ]];
  dZeros = If[FreeQ[num, dvar], {},
    With[{r = dvar /. Solve[num == 0, dvar]},
      If[r === dvar, {}, DeleteDuplicates[r]]]];
  kinZeros = If[FreeQ[num, dvar], {}, Select[numFacs, FreeQ[#, dvar] &]];
  {ap, facs, dPoles, kinFactors, numFacs, dZeros, kinZeros}
];

(* dot 目标生成: 基准指标全 1 + dot 分配到 P 个传播子 (所有分配) *)
dotTargets[top_, fam_, P_, maxDot_] := Module[{all, dot, nus},
  all = {};
  Do[
    nus = ConstantArray[1, P];
    parts = Flatten[Permutations /@ IntegerPartitions[dot, {P}, Range[0, dot]], 1];
    Do[
      If[Max[parts[[k]]] <= dot,
        AppendTo[all, j[fam, Sequence @@ (nus + parts[[k]])]]],
      {k, Length[parts]}],
    {dot, 1, maxDot}];
  DeleteDuplicates[LaportaSort[all]]
];

row[t_, m_, c_, dvar_] := Module[{ap, facs, dp, kin, numFacs, dz, kz},
  {ap, facs, dp, kin, numFacs, dz, kz} = analyzeCoeff[c, dvar];
  Print["| `", t, "` | `", m, "` | `", ap, "` | ",
    If[facs === {}, "—", StringRiffle[ToString /@ facs, " · "]], " | ",
    If[dp === {}, "—", ToString[dp]], " | ",
    If[kin === {}, "—", ToString[kin]], " | ",
    If[dz === {}, "—", ToString[dz]], " | ",
    If[kz === {}, "—", StringRiffle[ToString /@ kz, " · "]], " |"]
];

table[top_, fam_, targets_, masters_, dvar_, numeric_, title_] := Module[
  {res, rulesA, cand},
  Print["\n#### ", title];
  Print["| 目标积分 | 主积分 | Apart[$d] 后的系数 | 分母因子 | d 极点 | 运动学因子(分母) | d 零点(分子) | 运动学零点(分子) |"];
  Print["|---|---|---|---|---|---|---|---|"];
  res = BladeReduce[top, targets, masters, "Numeric" -> numeric];
  If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"],
    Print["  !! BladeReduce failed"]; Return[$Failed]];
  rulesA = Association[res["Rules"]];
  Print["(Blade masters: ", res["Masters"], ")"];
  Do[
    expr = rulesA[t];
    cnt = 0;
    Do[
      c = Together[Coefficient[expr, m]];
      If[c =!= 0, cnt++; row[t, m, c, dvar]],
      {m, res["Masters"]}],
    {t, targets}];
  Print["(目标数 ", Length[targets], ", 非零系数行 ", cnt, ")"];
];

(* ===== A: tri0 s3=0, 非完全退化运动学 M1!=M2 (2-master: j111 + j110) ===== *)
topT = Topology["tri0", {M1 -> 1, M2 -> 2, M3 -> 0}];
If[Length[$ScriptCommandLine] >= 3 && ToLowerCase[$ScriptCommandLine[[2]]] === "tri0",
  (* tri0-only 模式: 高 dot *)
  tTHi = dotTargets[topT, "tri0", 3, ToExpression[$ScriptCommandLine[[3]] /. {} -> 4]];
  table[topT, "tri0", tTHi,
    {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]}, $d, {},
    "tri0 (s3=0, M1=M2=1, 数值) — high dot"];
  Quit[],
  If[Length[$ScriptCommandLine] >= 3 && ToLowerCase[$ScriptCommandLine[[2]]] === "vc111",
    (* VC111-only 模式: 高 dot *)
    topVHi = Topology["VC111", {m1 -> 1, m2 -> 2, m3 -> 3}];
    tVHi = dotTargets[topVHi, "VC111", 3, ToExpression[$ScriptCommandLine[[3]] /. {} -> 3]];
    table[topVHi, "VC111", tVHi,
      {j["VC111", 1, 1, 1], j["VC111", 1, 1, 0], j["VC111", 1, 0, 1], j["VC111", 0, 1, 1]}, $d, {},
      "VC111 (m=1,2,3, 数值) — high dot"];
    Quit[],
    (* 默认全部 *)
    table[topT, "tri0", {j["tri0", 2, 1, 1], j["tri0", 1, 2, 1], j["tri0", 3, 1, 1], j["tri0", 2, 2, 1]},
      {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]}, $d, {},
      "tri0 (s3=0, M1=M2=1, 数值)"]]
];

(* ===== B: VC111 不等质量, 数值 ===== *)
topV = Topology["VC111", {m1 -> 1, m2 -> 2, m3 -> 3}];
table[topV, "VC111", {j["VC111", 2, 1, 1], j["VC111", 1, 1, 2], j["VC111", 3, 1, 1]},
  {j["VC111", 1, 1, 1], j["VC111", 1, 1, 0], j["VC111", 1, 0, 1], j["VC111", 0, 1, 1]}, $d, {},
  "VC111 (m=1,2,3, 数值)"];

(* ===== C: bubEqual 符号运动学 (对照: 分母含 4m1-s) ===== *)
topB = Topology["bubEqual"];
table[topB, "bubEqual", {j["bubEqual", 1, 2]},
  {j["bubEqual", 1, 1], j["bubEqual", 1, 0]}, $d, {},
  "bubEqual (符号运动学 m1,s, 对照)"];

Quit[];
