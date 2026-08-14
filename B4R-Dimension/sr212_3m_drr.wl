(* sr212_3m_drr.wl — SR212m3 sunrise 主积分的维数递推矩阵 (raising: d -> d-2) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];

fam = "SR212m3";
masters = {
  j[fam, 1, 0, 1, 0, 0],
  j[fam, 1, 0, 1, 0, 1],
  j[fam, 1, -1, 1, -1, 1]
};
seeds = Rest /@ (List @@ # & /@ masters);

cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];

Print["Masters: ", cleanName /@ masters];
Print["Seeds: ", seeds];

dr = TimeConstrained[
  DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds,
    Direction -> "Raising", Method -> "Blade"],
  7200, $Aborted];

If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[dr] || !KeyExistsQ[dr, "CMatrix"],
  Print["DRR failed: ", dr]; Quit[]];

CM = dr["CMatrix"];
Print["CMatrix dimensions: ", Dimensions[CM]];
Print["Prefactor[d] = ", dr["Prefactor"][d]];
Print["BladeMasters: ", cleanName /@ dr["BladeMasters"]];

out = OpenWrite["sr212_3m_drr.txt"];
WriteString[out, "# SR212m3 sunrise master dimensional recurrence (raising d -> d-2)\n\n"];
WriteString[out, "M_i(d-2) = Sum_j CMatrix[[i,j]] M_j(d)\n"];
WriteString[out, "Topology: SR212m3, propagators {1,3,5}=sunrise, {2,4}=ISP; symbolic msq, s.\n\n"];

WriteString[out, "Masters:\n"];
Do[WriteString[out, "  M[", ToString[i], "] = ", ToString[cleanName[masters[[i]]], InputForm], "\n"], {i, Length[masters]}];
WriteString[out, "\n"];

Do[
  WriteString[out, "M[", ToString[i], "](d-2) =\n"];
  Do[
    c = Together[CM[[i, j]]];
    If[c =!= 0,
      WriteString[out, "    + [", ToString[c, InputForm], "] M[", ToString[j], "](d)\n"]
    ],
    {j, Length[CM[[i]]]}];
  WriteString[out, "\n"],
  {i, Length[CM]}];

WriteString[out, "\n## CMatrix (因子化, 公共约去后)\n\n"];
Do[
  Do[
    c = Together[CM[[i, j]]];
    If[c =!= 0,
      WriteString[out, "CM[", ToString[i], ",", ToString[j], "] = ",
        ToString[Factor[c], InputForm], "\n"]
    ],
    {j, Length[CM[[i]]]}],
  {i, Length[CM]}];

Close[out];
Print["Saved sr212_3m_drr.txt"];
Print["DONE"];
