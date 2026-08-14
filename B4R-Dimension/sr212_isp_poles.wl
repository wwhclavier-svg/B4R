(* ::Package:: *)
(* sr212_isp_poles.wl — SR212 sunrise-subsector ISP 目标的 Blade 约化系数极点/零点表 *)
(* 约定: SR212 传播子 {1,3,5} 为 sunrise topsector; {2,4} 为相对 ISP (负指标). *)
(* 运行: wolframscript -script sr212_isp_poles.wl *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

dvar = $d;

(* 从 poly(var) 中提取数值根; wantMults=True 返回 {roots, mults} *)
numRoots[poly_, var_, wantMults_: False] := Module[{fl, roots, mults, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var],
    Return[If[wantMults, {{}, {}}, {}]]];
  fl = FactorList[poly];
  roots = {}; mults = {};
  Do[
    fac = fl[[i, 1]];
    If[FreeQ[fac, var], Continue[]];
    sol = TimeConstrained[Solve[fac == 0, var], 30, {}];
    If[MatchQ[sol, {{__Rule}} | {__Rule}],
      root = var /. First[sol];
      If[NumericQ[root],
        AppendTo[roots, root]; AppendTo[mults, fl[[i, 2]]]]
    ],
    {i, Length[fl]}];
  If[wantMults, {Sort[DeleteDuplicates[roots]], mults}, Sort[DeleteDuplicates[roots]]]
];

(* 系数信息提取: 返回 {d极点集, d零点集, 运动学分母因子} *)
coeffInfo[c_] := Module[{tc, den, num, dPoles, dZeros, kinFac},
  tc = Together[c];
  den = Denominator[tc];
  num = Numerator[tc];
  dPoles = If[den === 1, {}, numRoots[den, dvar]];
  dZeros = If[FreeQ[num, dvar], {}, numRoots[num, dvar]];
  kinFac = DeleteCases[Select[
    DeleteCases[FactorList[den][[All, 1]], _?NumericQ],
    FreeQ[#, dvar] &], 1];
  {dPoles, dZeros, kinFac}
];

(* 把 Blade 内部 hash 族名显示为 SR212 *)
cleanName[m_j] := j["SR212", Sequence @@ Drop[List @@ m, 1]];

top = Topology["SR212", {s -> 1}];

targets = {
  (* rank 1 ISP *)
  j["SR212", 1, -1, 1, 0, 1],
  j["SR212", 1, 0, 1, -1, 1],
  (* rank 2 ISP *)
  j["SR212", 1, -1, 1, -1, 1],
  j["SR212", 1, -2, 1, 0, 1],
  j["SR212", 1, 0, 1, -2, 1],
  (* dot on sunrise prop + rank 1 ISP *)
  j["SR212", 2, -1, 1, 0, 1],
  j["SR212", 2, 0, 1, -1, 1],
  j["SR212", 1, -1, 2, 0, 1],
  j["SR212", 1, 0, 2, -1, 1],
  j["SR212", 1, -1, 1, 0, 2],
  j["SR212", 1, 0, 1, -1, 2],
  (* dot + rank 2 ISP *)
  j["SR212", 2, -1, 1, -1, 1],
  j["SR212", 2, -2, 1, 0, 1],
  j["SR212", 1, -1, 2, -1, 1],
  j["SR212", 1, -2, 2, 0, 1]
};

Print["SR212 sunrise ISP targets: ", Length[targets]];
res = TimeConstrained[BladeReduce[top, targets], 3600, $Aborted];
If[res === $Aborted,
  Print["BladeReduce TIMEOUT"]; Quit[]
];

rulesA = Association[res["Rules"]];
mast = res["Masters"];
Print["Blade masters (", Length[mast], "): ", cleanName /@ mast];

(* 保存原始规则 *)
Save["sr212_isp_rules.m", {rulesA, mast, targets}];

(* 输出 Markdown 表 *)
out = OpenWrite["sr212_isp_reduction_table.txt"];
WriteString[out, "# SR212 sunrise-subsector ISP reduction coefficients (s=1)\n\n"];
WriteString[out, "约定: 传播子 {1,3,5}=sunrise topsector; {2,4}=ISP (负指标).\n\n"];
WriteString[out, "| 目标积分 | 主积分 | d 极点 | d 零点 | 运动学分母 |\n"];
WriteString[out, "|---|---|---|---|---|\n"];

Do[
  expr = rulesA[t];
  Do[
    c = TimeConstrained[Together[Coefficient[expr, m]], 120, $Failed];
    If[c === $Failed, Continue[]];
    If[c =!= 0,
      {dp, dz, kf} = coeffInfo[c];
      line = StringJoin[
        "| `", ToString[cleanName[t]], "` | `", ToString[cleanName[m]], "` | ",
        If[dp === {}, "—", ToString[dp]], " | ",
        If[dz === {}, "—", ToString[dz]], " | ",
        If[kf === {}, "—", ToString[kf]], " |\n"];
      WriteString[out, line]
    ],
    {m, mast}],
  {t, targets}
];
Close[out];

Print["Saved sr212_isp_rules.m and sr212_isp_reduction_table.txt"];
Print["DONE"];
