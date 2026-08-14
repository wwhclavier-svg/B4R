(* sr212_3m_isp_relations.wl — 从 v2 规则中提取并因子化若干典型约化关系 *)
Get["/home/ykm/work-knowledge/Projects/FIDev/FIDev.wl"];
Get["sr212_3m_isp_rules_v2.mx"];

cleanName[m_j] := j["SR212m3", Sequence @@ Drop[List @@ m, 1]];

sampleTargets = {
  j["SR212m3", 1, -1, 1, 0, 1],
  j["SR212m3", 1, -2, 1, 0, 1],
  j["SR212m3", 2, -1, 1, 0, 1],
  j["SR212m3", 2, -2, 1, 0, 1]
};

out = OpenWrite["sr212_3m_isp_relations.txt"];
WriteString[out, "# SR212m3 ISP 约化关系（因子化形式）\n\n"];
WriteString[out, "Topology: propagators {1,3,5}=sunrise topsector; {2,4}=ISP.\n"];
WriteString[out, "Numeric: msq=1, s=3/2.\n\n"];

Do[
  expr = rulesA[t] /. numericRules;
  WriteString[out, "## ", ToString[cleanName[t], InputForm], "\n\n"];
  WriteString[out, "```\n"];
  Do[
    c = Together[Coefficient[expr, m] /. numericRules];
    If[c =!= 0,
      WriteString[out, ToString[cleanName[m], InputForm], " : ",
        ToString[Factor[c], InputForm], "\n"]
    ],
    {m, mast}
  ];
  WriteString[out, "```\n\n"],
  {t, sampleTargets}
];

Close[out];
Print["Saved sr212_3m_isp_relations.txt"];
