(* sr212_3m_isp_poles_v3.wl — SR212-3m sunrise ISP 目标, 提高 rank/dot, 扩大 targets *)
(* 详细展示每个约化系数的 d 极点/零点 (含重数) 与因子化分子/分母 *)
(* 运行: wolframscript -script sr212_3m_isp_poles_v3.wl *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

dvar = $d;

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

cleanName[m_j] := j["SR212m3", Sequence @@ Drop[List @@ m, 1]];

(* 生成 targets: dot = (n1-1)+(n3-1)+(n5-1), rank = |n2|+|n4| *)
(* 约束: dot <= 2, rank 1..3 (dot=0) / 1..2 (dot=1,2), n2,n4 <= 0 *)
genTargets[] := Module[{list = {}, n1, n2, n3, n4, n5, dot, rank},
  Do[
    dot = (n1 - 1) + (n3 - 1) + (n5 - 1);
    If[dot < 0 || dot > 2, Continue[]];
    rank = Abs[n2] + Abs[n4];
    If[rank < 1, Continue[]];
    If[rank > 3, Continue[]];
    If[dot >= 1 && rank > 2, Continue[]];
    AppendTo[list, j["SR212m3", n1, n2, n3, n4, n5]],
    {n1, 1, 3}, {n3, 1, 3}, {n5, 1, 3},
    {n2, -3, 0}, {n4, -3, 0}
  ];
  DeleteDuplicates[list]
];

targets = genTargets[];

(* 显式 preferred masters (3 个) *)
preferredMasters = {
  j["SR212m3", 1, 0, 1, 0, 0],
  j["SR212m3", 1, 0, 1, 0, 1],
  j["SR212m3", 1, -1, 1, -1, 1]
};

Print["SR212m3 ISP targets (dot<=2, rank 1..3): ", Length[targets]];

(* 从因子化多项式提取 d 根及其重数; 返回 {list of {root, mult}, residual} *)
rootMult[poly_, var_] := Module[{fl, fac, mult, sol, root, out = {}, res = {}, i},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{{}, {}}]];
  fl = FactorList[poly];
  Do[
    fac = fl[[i, 1]];
    mult = fl[[i, 2]];
    If[FreeQ[fac, var], Continue[]];
    If[Exponent[fac, var] == 1,
      root = -Coefficient[fac, var, 0] / Coefficient[fac, var, 1];
      If[NumericQ[root], AppendTo[out, {root, mult}], AppendTo[res, {fac, mult}]],
      (* 高次因子: 尝试数值根 *)
      sol = Quiet[NSolve[fac == 0, var, WorkingPrecision -> 20]];
      If[Length[sol] > 0,
        Do[AppendTo[out, {(var /. sol[[k]]), mult}], {k, Length[sol]}],
        AppendTo[res, {fac, mult}]
      ]
    ],
    {i, Length[fl]}
  ];
  {Sort[out], res}
];

fmtRoots[list_, res_] := Module[{s, parts},
  parts = If[list === {}, {}, Map[ToString[First[#], InputForm] <> If[Last[#] > 1, "×" <> ToString[Last[#]], ""] &, list]];
  If[Length[res] > 0,
    AppendTo[parts, "…" <> ToString[Length[res]] <> " 高次因子"];
  ];
  If[parts === {}, "—", StringRiffle[parts, ", "]]
];

out = OpenWrite["sr212_3m_isp_poles_v3.txt"];
WriteString[out, "# SR212m3 (3-massive sunrise, msq=1, s=3/2) ISP 约化系数 — 详细极/零点表\n\n"];
WriteString[out, "拓扑: 传播子 {1,3,5} = sunrise topsector; {2,4} = ISP (负指标).\n"];
WriteString[out, "目标范围: dot = (n1-1)+(n3-1)+(n5-1) <= 2; rank = |n2|+|n4| ∈ {1,2,3} (dot=0) / {1,2} (dot>=1).\n"];
WriteString[out, "共 ", ToString[Length[targets]], " 个目标, 3 个 master.\n\n"];

WriteString[out, "## 汇总: 每目标 → 每 master 系数的 d 极点/零点\n\n"];
WriteString[out, "| target | master | d 极点(重数) | d 零点(重数) | 因子化分母 | 因子化分子 |\n"];
WriteString[out, "|---|---|---|---|---|---|\n"];

res = TimeConstrained[
  BladeReduce[Topology["SR212m3", numericRules], targets, preferredMasters,
    "Numeric" -> numericRules],
  7200, $Aborted];

If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"],
  Print["BladeReduce failed: ", res]; Quit[]];

rulesA = Association[res["Rules"]];
mast = res["Masters"];
Print["Blade masters: ", cleanName /@ mast];

DumpSave["sr212_3m_isp_rules_v3.mx", {rulesA, mast, targets, numericRules}];

Do[
  expr = rulesA[t] /. numericRules;
  Do[
    c = TimeConstrained[Together[Coefficient[expr, m] /. numericRules], 120, $Failed];
    If[c === $Failed, Continue[]];
    If[c =!= 0,
      den = Denominator[c];
      num = Numerator[c];
      {denRoots, denRes} = rootMult[den, dvar];
      {numRoots, numRes} = rootMult[num, dvar];
      line = StringJoin[
        "| `", ToString[cleanName[t], InputForm], "` | `",
        ToString[cleanName[m], InputForm], "` | ",
        fmtRoots[denRoots, denRes], " | ",
        fmtRoots[numRoots, numRes], " | `",
        ToString[Factor[den], InputForm], "` | `",
        ToString[Factor[num], InputForm], "` |\n"];
      WriteString[out, line]
    ],
    {m, mast}],
  {t, targets}
];
Close[out];

Print["Saved sr212_3m_isp_rules_v3.mx and sr212_3m_isp_poles_v3.txt"];
Print["DONE"];
