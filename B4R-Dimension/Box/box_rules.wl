(* box_rules.wl — BOX (1L4P) 约化规则生成 @ kin = {m1..4->1..4, s->5, t->6}
   分 dot 层 BladeReduce, 逐层增量保存 (box_rules_dotK.mx), 最后合并 box_rules.mx *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
kin = {m1 -> 1, m2 -> 2, m3 -> 3, m4 -> 4, M1 -> 1, M2 -> 2, M3 -> 3, M4 -> 4, s -> 5, t -> 6};
top = Topology["BOX", kin];
jT[inds__] := j["BOX", inds];

(* 目标集: 按 dot = Sum[nu]-4 分层 *)
perms[v_] := DeleteDuplicates[Permutations[v]];
dotTargets[dot_] := Module[{parts, out = {}},
  parts = Select[Flatten[Table[perms[p], {p, IntegerPartitions[4 + dot, {4}]}], 1],
    Min[#] >= 1 &];
  jT[Sequence @@ #] & /@ parts];
shapes7 = {{8,1,1,1}, {7,2,1,1}, {6,3,1,1}, {5,4,1,1}, {4,4,2,1}, {3,3,3,2}, {5,2,2,2}};
shapes8 = {{9,1,1,1}, {8,2,1,1}, {6,4,1,1}, {5,5,1,1}, {4,4,3,1}, {5,3,3,1}, {4,3,3,2}};
allTargets = Association[];
allTargets["dot0"] = jT[Sequence @@ #] & /@ Select[Tuples[{0, 1}, 4], Total[#] >= 1 &];
Do[allTargets["dot" <> ToString[d]] = dotTargets[d], {d, 1, 6}];
allTargets["dot7"] = jT[Sequence @@ #] & /@ shapes7;
allTargets["dot8"] = jT[Sequence @@ #] & /@ shapes8;
targetsAll = DeleteDuplicates[Flatten[Values[allTargets]]];
Print["总目标数: ", Length[targetsAll]];
Do[Print["  ", k, ": ", Length[allTargets[k]], " 个"], {k, Keys[allTargets]}];

rulesA = Association[];
masterList = {};
Do[lev = lv;
  tgts = allTargets[lev];
  Print["\n=== 层 ", lev, " (", Length[tgts], " 目标) ==="];
  t0 = AbsoluteTime[];
  res = TimeConstrained[BladeReduce[top, tgts, "Numeric" -> kin], 5400, $Aborted];
  Print["  耗时 ", Round[AbsoluteTime[] - t0], " s"];
  If[res === $Aborted || !AssociationQ[res] || !KeyExistsQ[res, "Rules"],
    Print["  层失败/超时: ", res]; Continue[]];
  rl = Association[res["Rules"]];
  Do[If[KeyExistsQ[rl, t], rulesA[t] = rl[t]], {t, tgts}];
  If[masterList === {}, masterList = res["Masters"]];
  Print["  有效规则: ", Length[Select[tgts, KeyExistsQ[rulesA, #] &]],
    "   masters: ", Length[res["Masters"]]];
  DumpSave["box_rules_dot" <> StringTake[lev, 3] <> ".mx", {rulesA, masterList}],
  {lv, Keys[allTargets]}];

(* corner 显式规则: j[BOX,nu] -> j[FIIBP...,nu] *)
famSym = If[masterList === {}, "FIIBPBOX", SymbolName[Head[First[masterList]]]];
cornerRules = Association[];
Do[nu = List @@ m;
  t = jT[Sequence @@ nu];
  cornerRules[t] = j[famSym, Sequence @@ nu],
  {m, masterList}];
Do[If[KeyExistsQ[cornerRules, t], rulesA[t] = cornerRules[t]], {t, allTargets["dot0"]}];

(* 目标元数据 *)
targInfo = Association[];
Do[nu = List @@ t;
  targInfo[t] = <|"nu" -> nu, "dot" -> Max[0, Total[nu] - 4],
    "shape" -> Sort[Select[nu, # >= 1 &], Greater]|>,
  {t, targetsAll}];
Print["\n总规则数: ", Length[rulesA]];
DumpSave["box_rules.mx", {rulesA, masterList, targetsAll, targInfo, kin}];
Print["Saved box_rules.mx  (masters = ", Length[masterList], ")"];
Print["DONE"];
