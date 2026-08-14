(* tb123_analyze.wl — 从 tb123_poles.mx 重新提取极点 + 对照候选集 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles.mx"];
Print["loaded: #targets=", Length[targets], " #masters=", Length[masters]];

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
dPoles[expr_] := Module[{ap, den, fl, roots, fac, sol},
  ap = Together[expr /. normD];
  den = Denominator[ap];
  If[den === 1, Return[{}]];
  fl = FactorList[den];
  roots = {};
  Do[fac = fl[[i,1]];
    If[!FreeQ[fac, d] && PolynomialQ[fac, d],
      sol = Quiet[Solve[fac == 0, d]];
      Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];

poleTable2 = {};
Do[target = targets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, AppendTo[poleTable2, {target, "NO RULE", {}}]; Continue[]];
  expr = rule[[1, 2]];
  poles = dPoles[expr];
  num = Numerator[Together[expr /. normD]];
  degD = Exponent[num, d];
  AppendTo[poleTable2, {target, poles, degD}],
  {k, Length[targets]}];

Print["=== Actual d-poles per target (fixed) ==="];
Do[Print[ToString[poleTable2[[k,1]]], "  poles=", poleTable2[[k,2]],
  "  degD(num)=", poleTable2[[k,3]]], {k, Length[poleTable2]}];

(* 运动学因子检查: 分母中非 d 部分 *)
Print["=== kinematic factors in denominator ==="];
Do[target = targets[[k]];
  rule = Select[rules, #[[1]] === target &];
  If[Length[rule] == 0, Continue[]];
  expr = rule[[1, 2]];
  ap = Together[expr /. normD];
  den = Denominator[ap];
  kfac = DeleteCases[FactorList[den][[All, 1]], 1];
  kfac = Select[kfac, FreeQ[#, d] &];
  If[Length[kfac] > 0, Print[ToString[target], "  kin: ", kfac]],
  {k, Length[targets]}];

DumpSave["tb123_poles2.mx", {targets, masters, rules, poleTable2}];
Print["saved tb123_poles2.mx"];
