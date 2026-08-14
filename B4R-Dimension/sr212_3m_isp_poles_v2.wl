(* ::Package:: *)
(* sr212_3m_isp_poles_v2.wl — 3-massive sunrise (SR212-3m) ISP 目标的 Blade 约化系数极点/零点表 *)
(* 约定: 传播子 {1,3,5} 为 sunrise topsector; {2,4} 为相对 ISP (负指标). *)
(* 改进: 增大 MaxIncrement, 显式指定 masters, 修复表格输出 *)
(* 运行: wolframscript -script sr212_3m_isp_poles_v2.wl *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

dvar = $d;

(* 手动注册一个无连字符的 sunrise 拓扑, 等价于 FIDev 的 SR212-3m *)
SetTopology["SR212m3", Association[
  "Label" -> "2L2P",
  "Loop" -> {l1, l2},
  "Leg" -> {p},
  "Propagators" -> {
    l1^2 - msq,
    (l1 + p)^2,
    l2^2 - msq,
    (l2 + p)^2,
    (l1 + l2 + p)^2 - msq
  },
  "MomCons" -> {},
  "Replacements" -> {p^2 -> s},
  "Top" -> {1, 0, 1, 0, 1}
]];
numericRules = {msq -> 1, s -> 3/2};

(* 从 poly(var) 中提取数值根 *)
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly];
  roots = {};
  Do[
    fac = fl[[i, 1]];
    If[FreeQ[fac, var], Continue[]];
    sol = TimeConstrained[Solve[fac == 0, var], 30, {}];
    If[MatchQ[sol, {{__Rule}} | {__Rule}],
      root = var /. First[sol];
      If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]
];

(* 系数信息提取: 返回 {d极点集, d零点集, 运动学分母因子(简短)} *)
coeffInfo[c_] := Module[{tc, den, num, dPoles, dZeros, kinFac},
  tc = Together[c];
  den = Denominator[tc];
  num = Numerator[tc];
  dPoles = If[den === 1, {}, numRoots[den, dvar]];
  dZeros = If[FreeQ[num, dvar], {}, numRoots[num, dvar]];
  kinFac = DeleteCases[Select[
    DeleteCases[FactorList[den][[All, 1]], _?NumericQ],
    FreeQ[#, dvar] &], 1];
  kinFac = If[Length[kinFac] > 3 || Total[LeafCount /@ kinFac] > 200,
    StringJoin["(...", ToString[Length[kinFac]], " factors, leafcount ",
      ToString[Total[LeafCount /@ kinFac]], ")"],
    kinFac];
  {dPoles, dZeros, kinFac}
];

cleanName[m_j] := j["SR212m3", Sequence @@ Drop[List @@ m, 1]];

top = Topology["SR212m3", numericRules];

targets = {
  (* rank 1 ISP *)
  j["SR212m3", 1, -1, 1, 0, 1],
  j["SR212m3", 1, 0, 1, -1, 1],
  (* rank 2 ISP *)
  j["SR212m3", 1, -1, 1, -1, 1],
  j["SR212m3", 1, -2, 1, 0, 1],
  j["SR212m3", 1, 0, 1, -2, 1],
  (* dot on sunrise prop + rank 1 ISP *)
  j["SR212m3", 2, -1, 1, 0, 1],
  j["SR212m3", 2, 0, 1, -1, 1],
  j["SR212m3", 1, -1, 2, 0, 1],
  j["SR212m3", 1, 0, 2, -1, 1],
  j["SR212m3", 1, -1, 1, 0, 2],
  j["SR212m3", 1, 0, 1, -1, 2],
  (* dot + rank 2 ISP *)
  j["SR212m3", 2, -1, 1, -1, 1],
  j["SR212m3", 2, -2, 1, 0, 1],
  j["SR212m3", 1, -1, 2, -1, 1],
  j["SR212m3", 1, -2, 2, 0, 1]
};

(* 显式指定 sunrise topsector corner 与双 ISP master 作为 preferred masters *)
preferredMasters = {
  j["SR212m3", 1, 0, 1, 0, 0],
  j["SR212m3", 1, 0, 1, 0, 1],
  j["SR212m3", 1, -1, 1, -1, 1]
};

Print["SR212m3 (3-massive sunrise) ISP targets: ", Length[targets]];
res = TimeConstrained[
  BladeReduce[top, targets, preferredMasters,
    "Numeric" -> numericRules,
    "MaxIncrement" -> 4,
    "BlackBoxRank" -> 4,
    "BlackBoxDot" -> 3,
    "Verbose" -> True],
  7200, $Aborted];
If[res === $Aborted,
  Print["BladeReduce TIMEOUT"]; Quit[]
];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"],
  Print["BladeReduce failed: ", res]; Quit[]
];

rulesA = Association[res["Rules"]];
mast = res["Masters"];
Print["Blade masters (", Length[mast], "): ", cleanName /@ mast];

(* 保存原始规则为可安全 DumpGet 的文件 *)
DumpSave["sr212_3m_isp_rules_v2.mx", {rulesA, mast, targets, numericRules}];

out = OpenWrite["sr212_3m_isp_reduction_table.txt"];
WriteString[out, "# SR212m3 (3-massive sunrise) ISP reduction coefficients\n\n"];
WriteString[out, "Topology: propagators {1,3,5}=sunrise topsector; {2,4}=ISP (negative indices).\n"];
WriteString[out, "Numeric: msq=1, s=3/2.\n\n"];
WriteString[out, "| target | master | d poles | d zeros | kinematic denominator |\n"];
WriteString[out, "|---|---|---|---|---|\n"];

Do[
  expr = rulesA[t] /. numericRules;
  Do[
    c = TimeConstrained[Together[Coefficient[expr, m] /. numericRules], 120, $Failed];
    If[c === $Failed, Continue[]];
    If[c =!= 0,
      {dp, dz, kf} = coeffInfo[c];
      line = StringJoin[
        "| `", ToString[cleanName[t], InputForm], "` | `",
        ToString[cleanName[m], InputForm], "` | ",
        If[dp === {}, "—", ToString[dp, InputForm]], " | ",
        If[dz === {}, "—", ToString[dz, InputForm]], " | ",
        If[kf === {}, "—", ToString[kf, InputForm]], " |\n"];
      WriteString[out, line]
    ],
    {m, mast}],
  {t, targets}
];
Close[out];

Print["Saved sr212_3m_isp_rules_v2.mx and sr212_3m_isp_reduction_table.txt"];
Print["DONE"];
