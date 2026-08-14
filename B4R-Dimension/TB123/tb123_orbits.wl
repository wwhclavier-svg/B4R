(* tb123_orbits.wl — TB123 ±2 轨道内残量方向共线性检验 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "TB123";
top = Topology["TB123"];
jT = j[fam, Sequence @@ #] &;

(* 合并全部规则: 15 原始 + rank5-8/dot+rank + rank3/4 *)
Get["tb123_poles2.mx"];
allR = rules;
Get["tb123_fracspan_rules.mx"];
allR = DeleteDuplicates[Join[allR, allRules]];
Get["tb123_rank34_rules.mx"];
allR = DeleteDuplicates[Join[allR, newRules]];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
rulesF[nu_] := First[Select[allR, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
resv[nu_, d0_] := Table[Quiet[Residue[coeffVec[nu][[i]] /. normD, {d, d0}]], {i, 22}] /. kinNum;

(* 各极点的携带目标 *)
carriers = <|4 -> {{1,1,1,1,1,1,0}, {2,1,1,1,1,1,0}, {1,2,1,1,1,1,0}, {1,1,2,1,1,1,0},
   {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0}, {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0},
   {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0}, {1,1,1,1,1,1,-1}, {1,1,1,1,1,1,-2},
   {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1}},
  6 -> {{2,1,1,1,1,1,0}, {1,1,2,1,1,1,0}, {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0},
   {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0}, {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0},
   {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1}},
  8 -> {{1,1,1,1,2,2,0}}, 2 -> {{1,1,1,1,1,1,-2}}, 0 -> {{1,1,1,1,1,1,-4}},
  -2 -> {{1,1,1,1,1,1,-6}}, 3 -> {{1,1,1,1,1,1,-1}, {2,1,1,1,1,1,-1}},
  1 -> {{1,1,1,1,1,1,-3}}, -1 -> {{1,1,1,1,1,1,-5}},
  4/3 -> {{1,1,1,1,1,1,-5}, {1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8}, {2,1,1,1,1,1,-6}},
  2/3 -> {{1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8}},
  -2/3 -> {{1,1,1,1,1,1,-8}}|>;

dirAt[p0_] := Module[{nus = carriers[p0], rvs},
  rvs = Select[Table[resv[nu, p0], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  rvs];
spanAt[p0_] := MatrixRank[N[dirAt[p0]]];

Print["\n================================================================"];
Print["[1] 各极点残量张成 (单极点内) — 与 SR212m3 的 span=1 对照"];
Print["================================================================"];
Do[Print["  d0=", p0, ": 携带者=", Length[carriers[p0]], "  span = ", spanAt[p0]],
  {p0, {4, 6, 8, 2, 0, -2, 3, 1, -1, 4/3, 2/3, -2/3}}];

Print["\n================================================================"];
Print["[2] ±2 轨道: 轨道内跨极点残量联合张成 (共线 ⟺ 联合 span = 1 或 = 单极点最大)"];
Print["================================================================"];
orbits = {{"A(偶)", {4, 6, 8, 2, 0, -2}}, {"B(奇)", {3, 1, -1}},
          {"C(8/3族)", {2/3}}, {"D(10/3族)", {4/3, -2/3}}};
Do[orb = o[[2]];
  union = {};
  Do[union = Join[union, N[dirAt[p0]]], {p0, orb}];
  spanU = MatrixRank[union];
  maxSingle = Max[spanAt /@ orb];
  Print["轨道 ", o[[1]], " {", orb, "}: 联合 span = ", spanU,
        "  vs 单极点最大 = ", maxSingle,
        "  ⟹ ", If[spanU === 1, "共线 ✓", If[spanU === maxSingle, "无新方向(子空间共享)", "有新方向(非共线)"]],
        "  (各极点 span: ", spanAt /@ orb, ")"],
  {o, orbits}];

Print["\n================================================================"];
Print["[3] 轨道 A 内代表方向两两 |cos| (锚点 4 的 corner 残量 vs 各极点)"];
Print["================================================================"];
rep[p0_] := First[dirAt[p0]];
Do[p0 = pl[[1]];
  Print["|cos(v@4, v@", p0, ")| = ",
        Abs[N[rep[4]] . N[rep[p0]]]/(Norm[N[rep[4]]] Norm[N[rep[p0]]])],
  {pl, {{6}, {8}, {2}, {0}, {-2}}}];
Print["\n结束"];
