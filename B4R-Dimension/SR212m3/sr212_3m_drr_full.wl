(* sr212_3m_drr_full.wl — 完整主积分基下的 raising 维数递推矩阵 *)
Get["Common.wl"];






(* 1. 完整主积分基 *)
bm = BladeMasters[Topology["SR212m3"]];
If[bm === $Failed || !ListQ[bm],
  Print["BladeMasters failed: ", bm]; Quit[]];
masters = DeleteDuplicates[bm[[2]]];
Print["Complete masters (", Length[masters], "): ", cleanName /@ masters];
seeds = Rest /@ (List @@ # & /@ masters);

(* 2. raising DRR *)
dr = TimeConstrained[
  DimensionalRecurrence[Topology["SR212m3"], fam, masters, seeds,
    Direction -> "Raising", Method -> "Blade"],
  7200, $Aborted];
If[dr === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[dr] || !KeyExistsQ[dr, "RaisingDRRMatrix"],
  Print["DRR failed: ", dr]; Quit[]];

CM = dr["RaisingDRRMatrix"];
effM = dr["BladeMasters"];
Print["CMatrix dims: ", Dimensions[CM]];
Print["BladeMasters (output basis): ", cleanName /@ effM];

(* 若输出基多于输入, 记录 *)
If[Length[effM] != Length[masters],
  Print["WARNING: output basis larger than input — basis incomplete."]];

out = OpenWrite["sr212_3m_drr_full.txt"];
WriteString[out, "# SR212m3 sunrise master dimensional recurrence (raising d -> d-2)\n\n"];
WriteString[out, "M_i(d-2) = Sum_j CMatrix[[i,j]] M_j(d)\n"];
WriteString[out, "Topology: SR212m3, propagators {1,3,5}=sunrise, {2,4}=ISP; symbolic msq, s.\n\n"];

WriteString[out, "Masters (input = output basis):\n"];
Do[WriteString[out, "  M[", ToString[i], "] = ", ToString[cleanName[masters[[i]]], InputForm], "\n"], {i, Length[masters]}];
WriteString[out, "\n"];

Do[
  WriteString[out, "M[", ToString[i], "](d-2) =\n"];
  Do[
    c = Together[CM[[i, j]]];
    If[c =!= 0,
      WriteString[out, "    + [", ToString[Factor[c], InputForm], "] M[", ToString[j], "](d)\n"]
    ],
    {j, Length[CM[[i]]]}];
  WriteString[out, "\n"],
  {i, Length[CM]}];

Close[out];
Print["Saved sr212_3m_drr_full.txt"];
Print["DONE"];
