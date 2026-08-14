(* 实验: blRes 行 a 与 blTargets[[a]] 的对应 — 用 sector 匹配定位 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];
kin = {s -> 3, s2 -> 1, msq -> 1};
top = Topology["NP222", kin];
fam = "NP222";
corners = Select[Tuples[{0, 1}, 7], Total[#] >= 1 &];
res = TimeConstrained[BladeReduce[top, j[fam, Sequence @@ #] & /@ corners, "Numeric" -> kin], 1800, $Aborted];
masters = res["Masters"];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, fam, masters, seeds, Direction -> "Raising", Method -> "Blade"], 7200, $Aborted];
If[drR === $Aborted || !AssociationQ[drR], Print["raising FAILED"]; Quit[]];
ai = drR["AllShiftedIntegrals"];
coeffM = drR["CoefficientMatrix"];
effM = drR["BladeMasters"];
sectorOf[idx_List] := Flatten[Position[idx, x_ /; x > 0]];
epsR = {FIDev`FIDRR`Private`epsBlade -> (4 - d)/2};
val[a_, j_] := N[coeffM[[a, j]] /. kin /. epsR /. d -> 5];

(* 对异常行 a=37: 列出它非零列的 effM sectors, 找出哪个目标 sector ⊇ 它们 *)
tgt37 = ai[[37]];
Print["目标 37: ", ToString[tgt37, InputForm], " sector ", sectorOf[Rest[List @@ tgt37]]];
nz37 = Select[Range[64], Abs[val[37, #]] > 10^-10 &];
Print["行 37 非零列: ", nz37];
Do[Print["  列 ", c, " effM ", ToString[effM[[c]], InputForm], " sector ",
  sectorOf[Rest[List @@ effM[[c]]]], " val=", val[37, c]], {c, nz37}];
(* 行 37 的 master sectors 并集 *)
msecs = Union[Flatten[sectorOf[Rest[List @@ effM[[#]]]] & /@ nz37]];
Print["行 37 master sectors 并集: ", msecs];
(* 找所有目标 a 使 sector(a) ⊇ msecs *)
cand = Select[Range[Length[ai]], SubsetQ[sectorOf[Rest[List @@ ai[[#]]]], msecs] &];
Print["候选目标 (sector ⊇ ", msecs, "): ", cand[[1 ;; Min[8, Length[cand]]]]];
Print["候选数: ", Length[cand]];
(* 也检查行 1 *)
nz1 = Select[Range[64], Abs[val[1, #]] > 10^-10 &];
Print["行 1 非零列: ", nz1, " 目标 1 sector ", sectorOf[Rest[List @@ ai[[1]]]]];
Do[Print["  列 ", c, " effM sector ", sectorOf[Rest[List @@ effM[[c]]]], " val=", val[1, c]], {c, nz1}];
Quit[];
