(* sr212_3m_s_scan.wl — 数值运动学下修改 s, 验证 d 极点不变、常数分母随 s 变 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];

cleanName[m_j] := j["SR212m3", Sequence @@ Drop[List @@ m, 1]];
dvar = $d;

targets = {
  j["SR212m3", 1, -3, 1, 0, 1],
  j["SR212m3", 1, -2, 1, -1, 1],
  j["SR212m3", 2, -1, 1, 0, 1],
  j["SR212m3", 3, -1, 1, 0, 1]
};
preferredMasters = {
  j["SR212m3", 1, 0, 1, 0, 0],
  j["SR212m3", 1, 0, 1, 0, 1],
  j["SR212m3", 1, -1, 1, -1, 1]
};

numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    If[Length[sol] > 0, root = var /. First[sol];
      If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]
];

out = OpenWrite["sr212_3m_s_scan.txt"];
WriteString[out, "# SR212m3 numeric s-scan: d poles vs constant denominators\n\n"];

Do[
  sval = svalIt;
  numericRules = {msq -> 1, s -> sval};
  res = BladeReduce[Topology["SR212m3", numericRules], targets, preferredMasters,
    "Numeric" -> numericRules];
  rulesA = Association[res["Rules"]];
  mast = res["Masters"];
  WriteString[out, "## s = ", ToString[sval, InputForm], "\n\n"];
  WriteString[out, "| target | master | d poles | constant denominator |\n"];
  WriteString[out, "|---|---|---|---|\n"];
  Do[
    expr = rulesA[t] /. numericRules;
    Do[
      c = Together[Coefficient[expr, m] /. numericRules];
      If[c =!= 0,
        den = Denominator[c];
        dp = numRoots[den, dvar];
        WriteString[out, "| `", ToString[cleanName[t], InputForm], "` | `",
          ToString[cleanName[m], InputForm], "` | ",
          If[dp === {}, "—", ToString[dp, InputForm]], " | `",
          ToString[Factor[den], InputForm], "` |\n"]
      ],
      {m, mast}],
    {t, targets}
  ];
  WriteString[out, "\n"],
  {svalIt, {1, 5}}
];

Close[out];
Print["Saved sr212_3m_s_scan.txt"];
Print["DONE"];
