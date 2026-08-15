(* 验证: NeatIBP 15 MI vs Blade 8 masters — 15 MI 用 Blade 约化到 8 基 *)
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
(* NeatIBP 的 15 MI *)
neatMI = {{1,1,1,1,1},{1,1,1,1,0},{0,0,1,1,1},{0,1,-1,1,1},{0,1,0,1,1},
          {1,-1,1,0,1},{1,0,1,-2,1},{1,0,1,-1,1},{1,0,1,0,1},{1,1,0,0,1},
          {1,0,1,1,0},{1,1,1,0,0},{0,0,1,0,1},{1,0,0,0,1},{1,0,1,0,0}};
(* Blade 8 masters (自动发现) *)
bladeM = {{1,0,1,0,0},{1,1,1,0,0},{0,1,0,1,1},{0,1,-1,1,1},
          {1,0,1,0,1},{1,-1,1,-1,1},{1,1,1,1,0},{1,1,1,1,1}};
targets = Map[j[fam, Sequence @@ #] &, neatMI];
m8 = Map[j[fam, Sequence @@ #] &, bladeM];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, targets, m8, "Numeric" -> kin], 3600, $Aborted];
t1 = AbsoluteTime[] - t0;
If[res === $Aborted || !AssociationQ[res], Print["FAILED"]; Quit[]];
Print["Blade 约化 15 NeatIBP-MI 到 8 基: ", t1, " s"];
rules = Association[(#[[1]] -> #[[2]]) & /@ res["Rules"]];
(* 对每个 NeatIBP MI: 看它在 8 基中的表达式 *)
Do[
  t = targets[[k]]; r = Together[rules[t]];
  (* 提取非零系数项 *)
  terms = List @@ r;   (* 和式 *)
  nz = Cases[r, c_.*j[_, __] :> {c, Cases[{r}, j[_, inds__] :> {inds}, Infinity]}, Infinity];
  (* 判断: 若是单个自身 → 是 master; 若是组合 → 可约化 *)
  Print["  MI[", ToString[neatMI[[k]], InputForm], "] -> 项数: ",
    If[Head[r] === Plus, Length[r], If[r === 0, 0, 1]]],
  {k, Length[targets]}];
(* 15 MI 中哪些在 8 基内 (恒等映射) *)
inBasis = Select[targets, MemberQ[m8, #] &];
Print["NeatIBP 15 MI 中在 Blade 8 基内的: ", Length[inBasis]];
Print["  共有的: ", ToString[Rest[List @@ #] & /@ inBasis, InputForm]];
extra = Complement[targets, m8];
Print["NeatIBP 特有 (不在 8 基): ", ToString[Rest[List @@ #] & /@ extra, InputForm]];
(* 特有 MI 的约化是否平凡 (= 自身, 即 Blade 也认为它独立) *)
Do[
  t = e; r = Together[rules[t]];
  Print["  ", ToString[Rest[List @@ t], InputForm], " 约化: ",
    ToString[r, InputForm] // StringTake[#, UpTo(120)] &],
  {e, extra}];
Quit[];
