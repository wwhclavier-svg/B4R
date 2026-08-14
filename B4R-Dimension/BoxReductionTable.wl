(* box: 约化系数 零点/极点 表 *)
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
rep = x_Symbol /; SymbolName[x] === "d" :> d;
coeffPZ[c_] := Module[{tc, dp, dz, kf},
  tc = Together[c];
  dp = If[Denominator[tc] === 1, {}, d /. Solve[Denominator[tc] == 0, d]];
  dz = If[FreeQ[Numerator[tc], d], {}, d /. Solve[Numerator[tc] == 0, d]];
  kf = DeleteCases[FactorList[Denominator[tc]][[All, 1]], _?NumericQ];
  {Sort[DeleteDuplicates[Select[dp, NumericQ[#] &]]],
   Sort[DeleteDuplicates[Select[dz, NumericQ[#] &]]],
   DeleteDuplicates[Select[kf, FreeQ[#, d] &]]}
];

topB = Topology["BOX", {M1 -> 0, M2 -> 0, M3 -> 0, M4 -> 0, s -> 3, t -> -1}];
targets = dotTargets[topB, "box", 4, 2];
res = BladeReduce[topB, targets];
rulesA = Association[res["Rules"]];
mast = res["Masters"];

Print["box (m=0, s=3, t=-1), masters = ", mast];
Print["| 目标 | 系数 d 极点 | 各 master 系数 d 零点 | 运动学分母因子 |"];
Print["|---|---|---|---|"];
Do[
  expr = rulesA[t] /. rep;
  allP = {}; allK = {}; zeroStr = {};
  Do[
    c = Together[Coefficient[expr, m]];
    If[c =!= 0,
      {p, z, kf} = coeffPZ[c];
      allP = Union[allP, p]; allK = Union[allK, kf];
      If[z =!= {}, AppendTo[zeroStr, "c[", m[[2 ;;]], "]=", z]]],
    {m, mast}];
  Print["`", t, "` | ", If[allP === {}, "—", ToString[allP]], " | ",
    If[zeroStr === {}, "—", StringJoin[zeroStr]], " | ",
    If[allK === {}, "—", ToString[allK]], " |"],
  {t, targets}];
