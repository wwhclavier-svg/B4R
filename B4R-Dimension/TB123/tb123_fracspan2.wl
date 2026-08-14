(* tb123_fracspan2.wl — 修正版: 先存新规则, 再合并旧 rank5/6 规则 *)
Get["Common.wl"];

top = Topology["TB123"];

newTargets = {
  jT[{1,1,1,1,1,1,-7}],
  jT[{1,1,1,1,1,1,-8}],
  jT[{2,1,1,1,1,1,-5}],
  jT[{2,1,1,1,1,1,-6}],
  jT[{2,2,1,1,1,1,-5}]
};
Print["=== BladeReduce ", Length[newTargets], " targets (cache 应加速) ==="];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, newTargets, {}], 3600, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED"]; Quit[]];
newRules = res["Rules"];
Print["# masters: ", Length[res["Masters"]]];
(* 先存新规则 *)
DumpSave["tb123_fracspan_new.mx", {newRules}];
(* 再合并旧 rank5/6 *)
If[FileExistsQ["tb123_frac_rules.mx"],
  Get["tb123_frac_rules.mx"];   (* 设 rules = 旧 rank5/6 *)
  allRules = DeleteDuplicates[Join[rules, newRules]],
  allRules = newRules];
DumpSave["tb123_fracspan_rules.mx", {allRules}];
Print["合并后规则数: ", Length[allRules], "  saved tb123_fracspan_rules.mx"];



Print["=== 扩展目标极点 (合并规则) ==="];
Do[target = newTargets[[k]];
  rule = Select[allRules, #[[1]] === target &];
  If[Length[rule] == 0, Print[ToString[target], "  NO RULE"]; Continue[]];
  Print[ToString[target], "  poles=", dPoles[rule[[1, 2]]]],
  {k, Length[newTargets]}];
