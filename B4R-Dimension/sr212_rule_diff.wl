(* 诊断: 指定 masters vs 自动 masters 路径的规则差异 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3"; kin = {s -> 3, msq -> 1};
top = Topology["SR212m3"];
corners = Select[Tuples[{0, 1}, 5], Total[#] >= 1 &];
dot1 = DeleteDuplicates[Flatten[Table[
  If[c[[i]] == 1, ReplacePart[c, i -> 2], Nothing], {c, corners}, {i, 5}], 1]];
targets = Map[j[fam, Sequence @@ #] &, Join[corners, dot1]];
masters8 = Map[j[fam, Sequence @@ #] &,
  {{1,0,1,0,0},{1,1,1,0,0},{0,1,0,1,1},{0,1,-1,1,1},{1,0,1,0,1},{1,-1,1,-1,1},{1,1,1,1,0},{1,1,1,1,1}}];
(* 指定 masters 路径 *)
res1 = BladeReduce[top, targets, masters8, "Numeric" -> kin];
(* 自动路径 *)
res2 = BladeReduce[top, targets, "Numeric" -> kin];
r1 = Association[(#[[1]] -> #[[2]]) & /@ res1["Rules"]];
r2 = Association[(#[[1]] -> #[[2]]) & /@ res2["Rules"]];
Print["res1 masters: ", ToString[Rest[List @@ #] & /@ res1["Masters"], InputForm]];
Print["res2 masters: ", ToString[Rest[List @@ #] & /@ res2["Masters"], InputForm]];
(* 找第一个不一致目标 *)
bad = Select[targets, Together[r1[#] - r2[#]] =!= 0 &];
Print["不一致数: ", Length[bad]];
If[Length[bad] > 0,
  t = bad[[1]];
  Print["目标: ", ToString[Rest[List @@ t], InputForm]];
  Print["  指定 masters 路径: ", ToString[r1[t], InputForm]];
  Print["  自动 masters 路径: ", ToString[r2[t], InputForm]];
  Print["  数值差 (d=5): ", N[(r1[t] - r2[t]) /. d -> 5 /. kin]]];
(* 指定路径的 MastersRules 结构 *)
epsR = Cases[res1["Rules"][[1, 2]], x_Symbol /; StringMatchQ[SymbolName[x], "eps*"], Infinity];
Print["规则中 eps 符号: ", DeleteDuplicates[epsR]];
Quit[];
