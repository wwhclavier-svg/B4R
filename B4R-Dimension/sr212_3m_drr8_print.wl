Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["sr212_3m_drr8.mx"];
fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
out = OpenWrite["sr212_3m_drr8.txt"];
WriteString[out, "# SR212m3 sunrise family — complete master basis (8) raising DRR\n\n"];
WriteString[out, "M_i(d-2) = Sum_j CMatrix[[i,j]] M_j(d)\n"];
WriteString[out, "Topology: propagators {1,3,5}=sunrise topsector, {2,4}=ISP; symbolic msq, s.\n\n"];
WriteString[out, "Masters (8):\n"];
Do[WriteString[out, "  M[", ToString[i], "] = ", ToString[cleanName[masters[[i]]], InputForm], "\n"], {i, Length[masters]}];
WriteString[out, "\n## CMatrix (factorized)\n\n"];
Do[
  WriteString[out, "### Row ", ToString[i], ": M[", ToString[i], "](d-2) =\n\n```\n"];
  Do[
    c = Together[CM[[i,j]]];
    If[c =!= 0,
      WriteString[out, ToString[Factor[c], InputForm], "  * M[", ToString[j], "](d)\n"]
    ],
    {j, Length[CM[[i]]]}];
  WriteString[out, "```\n\n"],
  {i, Length[CM]}];
Close[out];
Print["Saved sr212_3m_drr8.txt"];
Print["DONE"];
