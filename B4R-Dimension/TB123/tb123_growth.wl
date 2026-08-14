(* tb123_growth.wl — 高 rank / 高 dot 极点增长检验 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "TB123";
top = Topology["TB123"];
jT = j[fam, Sequence @@ #] &;
newTargets = {
  (* rank 方向: 继续 4-r 预言 *)
  jT[{1,1,1,1,1,1,-5}],   (* rank=5: 预言 {0,4} 附近, 观察是否继续出 -1 *)
  jT[{1,1,1,1,1,1,-6}],   (* rank=6: 观察累积 *)
  (* dot 方向: 双提升链继续 + 混合圈 *)
  jT[{1,1,1,1,3,3,0}],    (* dot=4 在 p5,p6: 预言 {4,6,8,10}? *)
  jT[{3,1,1,1,1,3,0}]     (* dot=4 混合 (p1 3次, p6 3次): 塔高? *)
};
Print["=== growth targets (", Length[newTargets], ") ==="];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, newTargets, {}], 3000, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED"]; Quit[]];
rules = res["Rules"];
Print["# masters: ", Length[res["Masters"]]];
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
poleOrd[expr_, d0_] := Module[{sd}, sd = Quiet[Series[expr /. normD, {d, d0, 3}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];
Do[target = newTargets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Print[ToString[target], "  NO RULE"]; Continue[]];
  expr = rule[[1, 2]];
  poles = dPoles[expr];
  ords = Table[If[NumericQ[poles[[j]]], poleOrd[expr, poles[[j]]], 0], {j, Length[poles]}];
  Print[ToString[target], "  poles=", poles, "  orders=", ords],
  {k, Length[newTargets]}];
