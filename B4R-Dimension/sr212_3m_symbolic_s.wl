(* sr212_3m_symbolic_s.wl — 检验约化系数极点是否依赖运动学 (符号 s, msq) *)
(* 用 BladeReduce 默认全符号运动学, 检查分母是否含 s/msq *)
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

cleanName[m_j] := j["SR212m3", Sequence @@ Drop[List @@ m, 1]];

(* 聚焦目标: 4 个 rank-3 (有极点) + 若干 dot 目标 *)
targets = {
  j["SR212m3", 1, -3, 1, 0, 1],
  j["SR212m3", 1, 0, 1, -3, 1],
  j["SR212m3", 1, -2, 1, -1, 1],
  j["SR212m3", 1, -1, 1, -2, 1],
  j["SR212m3", 2, -1, 1, 0, 1],
  j["SR212m3", 2, -2, 1, 0, 1],
  j["SR212m3", 3, -1, 1, 0, 1],
  j["SR212m3", 1, -1, 3, 0, 1]
};

preferredMasters = {
  j["SR212m3", 1, 0, 1, 0, 0],
  j["SR212m3", 1, 0, 1, 0, 1],
  j["SR212m3", 1, -1, 1, -1, 1]
};

Print["Symbolic-kinematics BladeReduce for ", Length[targets], " targets..."];
res = TimeConstrained[
  BladeReduce[Topology["SR212m3"], targets, preferredMasters,
    "Numeric" -> {}],
  7200, $Aborted];

If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"],
  Print["BladeReduce failed: ", res]; Quit[]];

rulesA = Association[res["Rules"]];
mast = res["Masters"];
Print["Blade masters: ", cleanName /@ mast];

out = OpenWrite["sr212_3m_symbolic_s.txt"];
WriteString[out, "# SR212m3 symbolic-kinematics reduction coefficients (d, msq, s symbolic)\n\n"];

Do[
  expr = rulesA[t];
  WriteString[out, "## ", ToString[cleanName[t], InputForm], "\n\n"];
  Do[
    c = Together[Coefficient[expr, m]];
    If[c =!= 0,
      den = Denominator[c];
      num = Numerator[c];
      denFac = Factor[den];
      numFac = Factor[num];
      (* 分母因子中是否含运动学符号 *)
      kinInDen = Select[DeleteCases[FactorList[den][[All, 1]], _?NumericQ],
        !FreeQ[#, msq] || !FreeQ[#, s] &];
      WriteString[out, "master ", ToString[cleanName[m], InputForm], ":\n"];
      WriteString[out, "  den = ", ToString[denFac, InputForm], "\n"];
      WriteString[out, "  num = ", ToString[numFac, InputForm], "\n"];
      If[kinInDen === {},
        WriteString[out, "  => 分母不含 s/msq (极点与运动学无关)\n\n"],
        WriteString[out, "  => 分母含运动学因子: ", ToString[kinInDen, InputForm], "\n\n"]
      ]
    ],
    {m, mast}],
  {t, targets}
];
Close[out];

Print["Saved sr212_3m_symbolic_s.txt"];
Print["DONE"];
