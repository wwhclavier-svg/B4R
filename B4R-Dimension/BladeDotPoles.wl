(* ::Package:: *)
(* BladeDotPoles.wl — 带 dot 积分的 Blade 约化系数极点分析 *)
(*
  目标: 对给定族, 定义带 dot (传播子幂次 >1) 的目标积分, 用 BladeReduce 约化,
        提取每个约化系数的分母零点 (d 极点), 与 CandidateDimPoles 的候选集对比:
          actual pole set (coefficients)  subset  CandidateDimPoles ?
  运行: wolframscript -script BladeDotPoles.wl
*)
Off[General::shdw];
$FIDevRoot = AbsoluteFileName[FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]];
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "DimBootstrap.wl"}]];

pass = 0; fail = 0;
ck[t_, c_] := If[TrueQ[c], pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

(* 约化系数极点: 对 target 的约化表达式, 每个 master 系数分母的 d 零点 *)
coeffPoles[expr_, masters_, dvar_] := DeleteDuplicates[Flatten[
  Table[With[{c = Together[Coefficient[expr, m]]},
    If[c === 0, {},
      dvar /. Solve[Denominator[c] == 0, dvar]]
  ], {m, masters}]]
];

dotTargets[top_, fam_, P_, maxDot_] := Module[{all, dot, nus},
  all = {};
  Do[
    nus = ConstantArray[1, P];
    (* 把总 dot 分配到 P 个传播子上 (所有分配方式) *)
    parts = Flatten[Permutations /@ IntegerPartitions[dot, {P}, Range[0, dot]], 1];
    Do[
      If[Max[parts[[k]]] <= dot,
        AppendTo[all, j[fam, Sequence @@ (nus + parts[[k]])]]],
      {k, Length[parts]}],
    {dot, 1, maxDot}];
  DeleteDuplicates[LaportaSort[all]]
];

analyze[top_, fam_, targets_, masters_, dMax_] := Module[
  {res, rules, cand, poleInts, allPoles, extra, line},
  Print["\n========== ", fam, " =========="];
  Print["  targets (dot>=1): ", targets];
  res = BladeReduce[top, targets, masters];
  If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"],
    Print["  !! BladeReduce failed"]; Return[$Failed]];
  rulesA = Association[res["Rules"]];
  Print["  Blade masters: ", res["Masters"]];
  Print["  reduced targets: ", Keys[rulesA]];

  poleInts = Join[targets, masters];
  cand = CandidateDimPoles[top, poleInts, $d, dMax];
  Print["  CandidateDimPoles (P, d>=2): ", cand];

  allPoles = {};
  Do[
    expr = rulesA[t];
    Print["  ", t, "  ->  ", expr];
    poles = Sort[Select[coeffPoles[expr, masters, $d], NumericQ[#] &]];
    allPoles = Union[allPoles, poles];
    extra = Select[poles, # >= 2 && # <= dMax && !MemberQ[cand, #] &];
    Print["       coeff poles: ", poles,
      If[extra === {}, "  [OK]", "  !! NOT in P: " <> ToString[extra]]],
    {t, targets}];
  extraAll = Select[allPoles, # >= 2 && # <= dMax && !MemberQ[cand, #] &];
  ck[fam <> ": 全部约化系数极点 ∩ [2," <> ToString[dMax] <> "] ⊆ CandidateDimPoles",
     extraAll === {}];
  If[extraAll =!= {}, Print["      !! uncovered: ", extraAll]];
];

(* ===== tri0: 无质量三角, s3=0 (M1=M2=1, M3=0) ===== *)
topT = Topology["tri0", {M1 -> 1, M2 -> 1, M3 -> 0}];
mT = {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]};
tT = dotTargets[topT, "tri0", 3, 2];
analyze[topT, "tri0-s3=0", tT, mT, 6];

(* ===== VC111: 2L 真空, 不等质量 m=1,2,3 ===== *)
topV = Topology["VC111", {m1 -> 1, m2 -> 2, m3 -> 3}];
mV = {j["VC111", 1, 1, 1], j["VC111", 1, 1, 0], j["VC111", 1, 0, 1], j["VC111", 0, 1, 1]};
tV = dotTargets[topV, "VC111", 3, 2];
analyze[topV, "VC111-123", tV, mV, 6];

Print["\n===== summary: ", pass, " PASS, ", fail, " FAIL ====="];
If[fail > 0, Exit[1], Exit[0]];
