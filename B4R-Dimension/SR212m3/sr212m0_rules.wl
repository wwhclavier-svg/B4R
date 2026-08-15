(* sr212m0_rules.wl — 无质量 SR212 约化规则: corner + dot<=4 目标 *)
(* 输出: sr212m0_rules.mx ({rulesA, masters, targetsAll}) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

SetTopology["SR212m0", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1}
]];
fam = "SR212m0";
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kin = {s -> 3/2};
top = Topology["SR212m0", kin];

targetsAll = {};
Do[dot = dk;
  Do[inds = Table[1 + di, {di, dd}];
    (* dot 提升: 5 个位置上的非负增量, 和为 dot *)
    comps = Flatten[Table[IntegerPartitions[dot, {5}, Range[0, dot]]], 1];
    comps = Select[comps, Length[#] == 5 &],
    {dd, 1}],
  {dk, 0}];
(* 直接构造: 所有指标 >=1 且 Total[inds]-5 <= dotMax 的目标 *)
dotMax = 4;
targetsAll = Select[
  Flatten[Table[j[fam, Sequence @@ i], {i, Tuples[Range[1, 5], 5]}]],
  Total[Rest[List @@ #]] - 5 <= dotMax &];
Print["目标数 (dot<=4): ", Length[targetsAll]];

t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, targetsAll, "Numeric" -> kin], 5400, $Aborted];
If[res === $Aborted || !AssociationQ[res], Print["BladeReduce FAILED/TIMEOUT"]; Quit[]];
rulesA = res["Rules"];
masters = res["Masters"];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s   masters: ", Length[masters]];
Print["masters: ", Rest /@ (List @@ # & /@ masters)];
Print["规则数: ", Length[rulesA]];
DumpSave["sr212m0_rules.mx", {rulesA, masters, targetsAll}];
Print["Saved sr212m0_rules.mx"];
Print["DONE"];
