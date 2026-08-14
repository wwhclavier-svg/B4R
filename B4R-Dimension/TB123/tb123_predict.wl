(* tb123_predict.wl — TB123 塔结构预言检验 *)
(* 预言1 (rank 方向): rank-r 新极点 = 4 - r  ==> rank3 -> {1, 4} *)
(* 预言2 (dot 方向):   dot 链 4->6->8->10...  ==> dot3 (j[3,1,1,1,1,1,0]) -> {4,6,8,10} *)
(* 预言3: 双提升链 (prop 5,6) j[1,1,1,1,2,2,1] (dot=3 双) -> {4,6,8,10}? *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "TB123";
top = Topology["TB123"];
jT = j[fam, Sequence @@ #] &;

newTargets = {
  (* rank 方向 *)
  jT[{1,1,1,1,1,1,-3}],   (* rank=3: 预言 {1, 4} *)
  jT[{1,1,1,1,1,1,-4}],   (* rank=4: 预言 {0, 4} *)
  (* dot 方向 *)
  jT[{3,1,1,1,1,1,0}],    (* dot=3 单链: 预言 {4,6,8,10} *)
  jT[{2,2,1,1,2,2,0}],    (* dot=4 双侧: 预言 {4,6,8,10,12} *)
  (* 双提升链继续 *)
  jT[{1,1,1,1,2,2,1}]     (* 双提升+dot 在同链上 = dot=3? 预言 {4,6,8,10} *)
};

Print["=== prediction targets (", Length[newTargets], ") ==="];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, newTargets, {}], 3000, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED: ", res]; Quit[]];

masters = res["Masters"];
rules = res["Rules"];
Print["# masters: ", Length[masters]];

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

Print["=== predicted vs actual poles ==="];
pred = {{1,1,1,1,1,1,-3} -> {1, 4}, {1,1,1,1,1,1,-4} -> {0, 4},
        {3,1,1,1,1,1,0} -> {4, 6, 8, 10}, {2,2,1,1,2,2,0} -> {4, 6, 8, 10, 12},
        {1,1,1,1,2,2,1} -> {4, 6, 8, 10}};
Do[target = newTargets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Print[ToString[target], "  NO RULE"]; Continue[]];
  expr = rule[[1, 2]];
  poles = dPoles[expr];
  nu = Rest[List @@ target];
  p = nu /. pred;
  Print[ToString[target], "  actual=", poles, "  predicted=", p,
    "   match: ", Sort[poles] === Sort[p]],
  {k, Length[newTargets]}];
