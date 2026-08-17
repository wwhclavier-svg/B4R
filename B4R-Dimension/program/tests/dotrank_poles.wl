(* dotrank_poles.wl - Q1: dot+rank 极点集; Q2: 每目标参数空间维数 (全 Laurent 系数张成) *)
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
dR = Symbol["d"];
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
coeffV[nu_List] := Module[{tgt = FIDev`FIIBP`"j"["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[Length[effM22], pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];

str = "";
rows = {};   (* {dot, rank, nu, poles(带阶), paramDim} *)
Do[
  nu = Map[Rest[List @@ #] &, Keys[rulesB]][[k]];
  dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
  rank = -nu[[7]];
  cv = coeffV[nu];
  If[!VectorQ[cv] || MemberQ[cv, $Missing], Continue[]];
  poles = DeleteDuplicates[Flatten[
    Table[Quiet[dR /. Solve[Denominator[Together[cv[[i]]]] == 0, dR]], {i, Length[cv]}]]];
  poles = Select[poles, NumericQ];
  poleInfo = {};
  allCoeff = {};
  Do[
    p = poles[[kk]];
    nminVals = Table[
      With[{s = Quiet[Series[cv[[i]], {dR, p, 5}]]},
        If[Head[s] === SeriesData, s[[4]], 0]],
      {i, Length[cv]}];
    m = -Min[nminVals];
    AppendTo[poleInfo, {p, m}];
    Do[
      rv = Together[Table[Quiet[SeriesCoefficient[cv[[i]], {dR, p, order}]], {i, 22}] /. kinNum];
      If[!AllTrue[rv, # === 0 &], AppendTo[allCoeff, rv]],
      {order, -m, 1}],
    {kk, Length[poles]}];
  paramDim = If[Length[allCoeff] > 0, MatrixRank[Rationalize[allCoeff]], 0];
  AppendTo[rows, {dot, rank, nu, poleInfo, paramDim}],
  {k, Length[Keys[rulesB]]}];

(* Q1: 按 (dot, rank) 分组列极点集 *)
str = str <> "== Q1: dot+rank 目标极点集 ==\n";
keyF[dot_, rank_] := dot <> "d" <> ToString[rank] <> "r";
grp = GroupBy[rows, #[[1]] &];
Do[
  dot = d0v;
  grp2 = GroupBy[grp[dot], #[[2]] &];
  Do[
    rank = rv;
    targets = grp2[rank];
    If[Length[targets] > 0 && (dot > 0 || rank > 1),
      str = str <> "dot=" <> ToString[dot] <> " rank=" <> ToString[rank] <> " (" <>
        ToString[Length[targets]] <> " 目标):\n";
      Do[
        t = targets[[j]];
        str = str <> "  " <> ToString[t[[3]]] <> " 极点(阶): " <>
          ToString[Map[If[#[[2]] == 1, #[[1]], #[[1]] <> "^" <> ToString[#[[2]]] &[ToString[#[[1]]]]] &, t[[4]]]] <> "\n",
        {j, Length[targets]}]],
    {rv, Sort[Keys[grp2]]}],
  {d0v, Sort[Keys[grp]]}];

(* Q2: 每目标参数空间维数, 按 rank 排序 *)
str = str <> "\n== Q2: 参数空间维数 (全 Laurent 系数张成) ==\n";
sorted = SortBy[rows, {-#[[2]] &, #[[1]] &}];
str = str <> "dot\trank\t目标\t极点(阶)\tparamDim\n";
Do[
  t = sorted[[k]];
  str = str <> ToString[t[[1]]] <> "\t" <> ToString[t[[2]]] <> "\t" <> ToString[t[[3]]] <> "\t" <>
    ToString[t[[4]]] <> "\t" <> ToString[t[[5]]] <> "\n",
  {k, Length[sorted]}];
Export["/root/sr212_stage0/tb123run/dotrank_poles.txt", str, "Text"];
Print[str];
