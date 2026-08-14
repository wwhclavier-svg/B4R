(* tb123_fracspan.wl — 8/3、10/3 处残量空间分析: 扩展目标集 + 嵌套检验 *)
Get["Common.wl"];

top = Topology["TB123"];


(* 扩展目标: 高 rank + dot+rank 组合 *)
newTargets = {
  jT[{1,1,1,1,1,1,-7}],   (* rank7 *)
  jT[{1,1,1,1,1,1,-8}],   (* rank8 *)
  jT[{2,1,1,1,1,1,-5}],   (* dot1 + rank5 *)
  jT[{2,1,1,1,1,1,-6}],   (* dot1 + rank6 *)
  jT[{2,2,1,1,1,1,-5}]    (* dot2 + rank5 *)
};
Print["=== BladeReduce ", Length[newTargets], " targets ==="];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, newTargets, {}], 3600, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED"]; Quit[]];
rules = res["Rules"];
Print["# masters: ", Length[res["Masters"]]];
(* 合并已有的 rank5/6 规则 *)
If[FileExistsQ["tb123_frac_rules.mx"],
  Get["tb123_frac_rules.mx"];
  rules = DeleteDuplicates[Join[rules, fracRules]],
  fracRules = rules];
DumpSave["tb123_fracspan_rules.mx", {rules}];



Print["=== 扩展目标的极点 ==="];
Do[target = newTargets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Print[ToString[target], "  NO RULE"]; Continue[]];
  Print[ToString[target], "  poles=", dPoles[rule[[1, 2]]]],
  {k, Length[newTargets]}];
Print["saved tb123_fracspan_rules.mx"];
