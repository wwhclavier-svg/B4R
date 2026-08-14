(* sr212_3m_isp_poles_v4.wl — 塔检验: 扩展 rank/dot *)
(* 预言: (上塔) dot=1,rank=3 目标应有 d 极点 8/3; dot=2 继续到 14/3.        *)
(*       (下塔) rank=4,dot=0 目标应有 -4/3; rank=5 应有 -10/3 (及从 0 出发的 -2,-4). *)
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

(* 目标集:
   A) dot=1..2, rank=3  (上塔伙伴)
   B) rank=4..5, dot=0  (下塔伙伴) *)
genTargets[] := Module[{list = {}, dot, rank},
  Do[
    dot = (n1 - 1) + (n3 - 1) + (n5 - 1);
    rank = Abs[n2] + Abs[n4];
    If[rank == 3 && (dot == 1 || dot == 2),
      AppendTo[list, j["SR212m3", n1, n2, n3, n4, n5]]];
    If[dot == 0 && (rank == 4 || rank == 5),
      AppendTo[list, j["SR212m3", n1, n2, n3, n4, n5]]],
    {n1, 1, 3}, {n3, 1, 3}, {n5, 1, 3},
    {n2, -5, 0}, {n4, -5, 0}
  ];
  DeleteDuplicates[list]
];

targets = genTargets[];
Print["targets: ", Length[targets]];

preferredMasters = {
  j["SR212m3", 1, 0, 1, 0, 0],
  j["SR212m3", 1, 0, 1, 0, 1],
  j["SR212m3", 1, -1, 1, -1, 1]
};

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

fmtRoots[list_, res_] := Module[{parts},
  parts = If[list === {}, {}, Map[ToString[First[#], InputForm] <> If[Last[#] > 1, "×" <> ToString[Last[#]], ""] &, list]];
  If[Length[res] > 0, AppendTo[parts, "…" <> ToString[Length[res]] <> " 高次因子"]];
  If[parts === {}, "—", StringRiffle[parts, ", "]]
];

out = OpenWrite["sr212_3m_isp_poles_v4.txt"];
WriteString[out, "# SR212m3 塔检验 (msq=1, s=3/2): dot=1,2 rank=3 + rank=4,5 dot=0\n\n"];
WriteString[out, "预言: dot=1 rank=3 → 极点 8/3; dot=2 rank=3 → 14/3; rank=4 → -4/3; rank=5 → -10/3.\n\n"];
WriteString[out, "| target | master | d 极点(重数) | d 零点(重数) | 因子化分母 |\n"];
WriteString[out, "|---|---|---|---|---|\n"];

t0 = AbsoluteTime[];
res = TimeConstrained[
  BladeReduce[Topology["SR212m3", numericRules], targets, preferredMasters,
    "Numeric" -> numericRules],
  10800, $Aborted];
Print["BladeReduce time: ", Round[AbsoluteTime[] - t0], " s"];

If[res === $Aborted, Print["TIMEOUT"]; Close[out]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"],
  Print["BladeReduce failed: ", res]; Close[out]; Quit[]];

rulesA = Association[res["Rules"]];
mast = res["Masters"];
Print["Blade masters: ", cleanName /@ mast];
DumpSave["sr212_3m_isp_rules_v4.mx", {rulesA, mast, targets, numericRules}];

Do[
  expr = rulesA[t] /. numericRules;
  Do[
    c = TimeConstrained[Together[Coefficient[expr, m] /. numericRules], 300, $Failed];
    If[c === $Failed, Continue[]];
    If[c =!= 0,
      {denRoots, denRes} = rootMult[Denominator[c], dvar];
      {numRoots, numRes} = rootMult[Numerator[c], dvar];
      WriteString[out, StringJoin[
        "| `", ToString[cleanName[t], InputForm], "` | `",
        ToString[cleanName[m], InputForm], "` | ",
        fmtRoots[denRoots, denRes], " | ",
        fmtRoots[numRoots, numRes], " | `",
        ToString[Factor[Denominator[c]], InputForm], "` |\n"]]
    ],
    {m, mast}],
  {t, targets}
];
Close[out];
Print["Saved sr212_3m_isp_rules_v4.mx and sr212_3m_isp_poles_v4.txt"];
Print["DONE"];
