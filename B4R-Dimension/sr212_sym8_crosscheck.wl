(* 验证: NeatIBP sym=True 的 8 MI 用 Blade 约化到 Blade 8 masters (基等价) *)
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
(* NeatIBP sym=True 的 8 MI *)
neatMI8 = {{1,1,1,1,1},{1,1,1,1,0},{0,1,-1,1,1},{0,1,0,1,1},
           {1,0,1,-2,1},{1,0,1,0,1},{1,1,1,0,0},{1,0,1,0,0}};
(* Blade 8 masters *)
bladeM = {{1,0,1,0,0},{1,1,1,0,0},{0,1,0,1,1},{0,1,-1,1,1},
          {1,0,1,0,1},{1,-1,1,-1,1},{1,1,1,1,0},{1,1,1,1,1}};
targets = Map[j[fam, Sequence @@ #] &, neatMI8];
m8 = Map[j[fam, Sequence @@ #] &, bladeM];
res = TimeConstrained[BladeReduce[top, targets, m8, "Numeric" -> kin], 3600, $Aborted];
If[res === $Aborted || !AssociationQ[res], Print["FAILED"]; Quit[]];
rules = Association[(#[[1]] -> #[[2]]) & /@ res["Rules"]];
Print["=== NeatIBP sym 8 MI 在 Blade 8 基下的表达式 ==="];
Do[
  t = targets[[k]]; r = Together[rules[t]];
  Print["  ", ToString[neatMI8[[k]], InputForm], "  ->  ", ToString[r, InputForm]],
  {k, Length[targets]}];
(* 关键: {1,0,1,-2,1} vs {1,-1,1,-1,1} 的基变换 *)
Print["Blade 8 masters: ", ToString[bladeM, InputForm]];
Print["NeatIBP sym 8 MI: ", ToString[neatMI8, InputForm]];
common = Intersection[neatMI8, bladeM];
Print["公共 MI: ", ToString[common, InputForm], " (", Length[common], "/8)"];
Quit[];
