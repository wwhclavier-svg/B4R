(* box 族: 系数极点 vs UV/IR superset *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

dotTargets[top_, fam_, P_, maxDot_] := Module[{all, dot, nus},
  all = {};
  Do[
    nus = ConstantArray[1, P];
    parts = Flatten[Permutations /@ IntegerPartitions[dot, {P}, Range[0, dot]], 1];
    Do[If[Max[parts[[k]]] <= dot, AppendTo[all, j[fam, Sequence @@ (nus + parts[[k]])]]],
      {k, Length[parts]}],
    {dot, 1, maxDot}];
  DeleteDuplicates[LaportaSort[all]]
];

topB = Topology["BOX", {M1 -> 0, M2 -> 0, M3 -> 0, M4 -> 0, s -> 3, t -> -1}];
targets = dotTargets[topB, "box", 4, 2];
Print["box 目标 (dot 1-2, ", Length[targets], " 个): ", targets];
res = BladeReduce[topB, targets];
Print["Blade masters: ", res["Masters"]];
rulesA = Association[res["Rules"]];
rep = x_Symbol /; SymbolName[x] === "d" :> d;

superset[top_, int_] := Module[{pd = PDList[top], lm = LoopMom[top], nus, P, L, poles, sub},
  nus = Rest[List @@ int]; P = Length[nus]; L = Length[lm];
  poles = {};
  (* IR 端点: d = 2 nu_a *)
  Do[AppendTo[poles, 2 nus[[a]]], {a, P}];
  (* IR 含圈子图: d = 2 Sum[nu_g]/L_g *)
  Do[
    sub = Range[P][[s]];
    If[Length[sub] >= 2,
      Lg = Count[lm, x_ /; Count[sub, a_ /; !FreeQ[pd[[a]], x]] >= 2];
      If[Lg >= 1, AppendTo[poles, 2 Total[nus[[sub]]]/Lg]]],
    {s, Subsets[Range[P], {2, P}]}];
  (* UV 整体: d = 2(Sum nu + k)/L *)
  Do[AppendTo[poles, 2 (Total[nus] + k)/L], {k, 0, 3}];
  Sort[DeleteDuplicates[Select[poles, IntegerQ[#] &]]]
];

Print["\n目标 | 系数极点 | UV/IR superset | 涵盖?"];
Do[
  expr = rulesA[t] /. rep;
  poles = {};
  Do[
    c = Together[Coefficient[expr, m]];
    If[c =!= 0,
      poles = Union[poles, Flatten[{d /. Solve[Denominator[c] == 0, d]}] /. {d -> Nothing}]],
    {m, res["Masters"]}];
  poles = Sort[Select[poles, NumericQ[#] &]];
  ss = superset[topB, t];
  cov = Complement[poles, ss];
  Print[t, " | ", poles, " | ", ss, " | ", If[cov === {}, "OK", "!! 未涵盖: " <> ToString[cov]]],
  {t, targets}];
