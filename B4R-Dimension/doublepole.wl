(* 检验: 约化系数分母是否有 d 的重复因子 (double/higher pole) *)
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

scan[top_, fam_, masters_, maxDot_, title_] := Module[{targets, res, rulesA, counts, rep},
  Print["===== ", title, " ====="];
  targets = dotTargets[top, fam, Length[masters[[1]]] - 1, maxDot];
  res = BladeReduce[top, targets, masters];
  rulesA = Association[res["Rules"]];
  rep = x_Symbol /; SymbolName[x] === "d" :> d;
  counts = {};
  Do[
    expr = rulesA[t] /. rep;
    Do[
      c = Together[Coefficient[expr, m]];
      If[c =!= 0,
        facs = FactorList[Denominator[c]];
        Do[
          If[!FreeQ[f[[1]], d] && f[[2]] > 1,
            AppendTo[counts, {t, m, f[[1]], f[[2]]}]],
          {f, facs}]],
      {m, res["Masters"]}],
    {t, targets}];
  If[counts === {},
    Print["  目标数 ", Length[targets], ": 无非平凡重数 (所有 d 因子指数 1)"],
    Print["  !! 发现重因子: ", counts]];
];

(* A: tri0 数值, dot 1-5 *)
scan[Topology["tri0", {M1 -> 1, M2 -> 2, M3 -> 0}], "tri0",
  {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]}, 5,
  "tri0 数值 (M1=1,M2=2,M3=0), dot 1-5"];

(* B: tri0 符号运动学, dot 1-2 *)
scan[Topology["tri0"], "tri0S",
  {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]}, 2,
  "tri0 符号运动学, dot 1-2"];
