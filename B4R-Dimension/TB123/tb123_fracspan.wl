(* tb123_fracspan.wl — 8/3、10/3 处残量空间分析: 扩展目标集 + 嵌套检验 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "TB123";
top = Topology["TB123"];
jT = j[fam, Sequence @@ #] &;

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

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
dPoles[expr_] := Module[{ap, den, fl, roots, fac, sol},
  ap = Together[expr /. normD];
  den = Denominator[ap];
  If[den === 1, Return[{}]];
  fl = FactorList[den];
  roots = {};
  Do[fac = fl[[i, 1]];
    If[!FreeQ[fac, d] && PolynomialQ[fac, d],
      sol = Quiet[Solve[fac == 0, d]];
      Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
Print["=== 扩展目标的极点 ==="];
Do[target = newTargets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Print[ToString[target], "  NO RULE"]; Continue[]];
  Print[ToString[target], "  poles=", dPoles[rule[[1, 2]]]],
  {k, Length[newTargets]}];
Print["saved tb123_fracspan_rules.mx"];
