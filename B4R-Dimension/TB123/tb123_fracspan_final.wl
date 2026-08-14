(* tb123_fracspan_final.wl — 分数零点完整残量空间分析 (15 原始 + 7 rank/dot+rank 目标) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];          (* rules: 15 原始目标 *)
origRules = rules;
Get["tb123_fracspan_rules.mx"];  (* {allRules}: rank5-8 + dot+rank *)
allRules = DeleteDuplicates[Join[origRules, allRules]];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
CMd = CM /. normD;
rulesF[nu_] := First[Select[allRules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lc[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;

fracTargets = {{1,1,1,1,1,1,-5}, {1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8},
               {2,1,1,1,1,1,-5}, {2,1,1,1,1,1,-6}, {2,2,1,1,1,1,-5}};

spans[d0_, nus_] := Module[{r1s, r0s, r2s},
  r1s = Select[Table[lc[nu, d0, -1], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  r0s = Select[Table[lc[nu, d0, 0], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  r2s = Select[Table[lc[nu, d0, -2], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  {r1s, r0s, r2s}];

Print["================================================================"];
Print["[1] d0=4/3 (sp=10/3, nullity 6): 携带者 5 个 (rank5,6,7,8, dot1+rank6)"];
Print["================================================================"];
(* 直接找有 4/3 极点的: 检查分母含 (d - 4/3) *)
hasPole[nu_, d0_] := Module[{den, fl},
  den = Denominator[Together[rulesF[nu] /. normD]];
  If[den === 1, False,
    fl = FactorList[den];
    AnyTrue[fl, (! FreeQ[#[[1]], d]) && (#[[1]] /. d -> d0) === 0 &]]];
nus43 = Select[fracTargets, hasPole[#, 4/3] &];
Print["携带 4/3 的目标: ", nus43];
{r1s, r0s, r2s} = spans[4/3, nus43];
Print["span(r1) = ", MatrixRank[N[r1s]], "  (", Length[r1s], " 个残量)"];
Print["span(r0) = ", MatrixRank[N[r0s]];
Print["span(r2) = ", If[Length[r2s] > 0, MatrixRank[N[r2s]], "无(均一阶)"]];
Print["联合 span(r1∪r0) = ", MatrixRank[Join[N[r1s], N[r0s]]], "  vs nullity 6"];
Print["嵌套? span(r1) ⊆ span(r0): ", MatrixRank[Join[N[r1s], N[r0s]]] === MatrixRank[N[r0s]]];
Print["残量两两 |cos| 范围: ", Min[Flatten[Table[If[i < j, Abs[N[r1s[[i]]].N[r1s[[j]]]]/(Norm[N[r1s[[i]]]] Norm[N[r1s[[j]]]]), Nothing], {i, Length[r1s]}, {j, Length[r1s]}]]],
  " .. ", Max[Flatten[Table[If[i < j, Abs[N[r1s[[i]]].N[r1s[[j]]]]/(Norm[N[r1s[[i]]]] Norm[N[r1s[[j]]]]), Nothing], {i, Length[r1s]}, {j, Length[r1s]}]]]];

Print["\n================================================================"];
Print["[2] d0=2/3 (sp=8/3, nullity 6): 携带者 3 个 (rank6,7,8)"];
Print["================================================================"];
nus23 = Select[fracTargets, hasPole[#, 2/3] &];
Print["携带 2/3 的目标: ", nus23];
{r1s2, r0s2, r2s2} = spans[2/3, nus23];
Print["span(r1) = ", MatrixRank[N[r1s2]], "  (", Length[r1s2], " 个残量)"];
Print["span(r0) = ", MatrixRank[N[r0s2]];
Print["联合 span(r1∪r0) = ", MatrixRank[Join[N[r1s2], N[r0s2]]], "  vs nullity 6"];
Print["残量两两 |cos| 范围: ", Min[Flatten[Table[If[i < j, Abs[N[r1s2[[i]]].N[r1s2[[j]]]]/(Norm[N[r1s2[[i]]]] Norm[N[r1s2[[j]]]]), Nothing], {i, Length[r1s2]}, {j, Length[r1s2]}]]],
  " .. ", Max[Flatten[Table[If[i < j, Abs[N[r1s2[[i]]].N[r1s2[[j]]]]/(Norm[N[r1s2[[i]]]] Norm[N[r1s2[[j]]]]), Nothing], {i, Length[r1s2]}, {j, Length[r1s2]}]]]];

Print["\n================================================================"];
Print["[3] rank8 的 -2/3 极点 (sp=4/3, 非 S 点): 吸收?"];
Print["================================================================"];
p23m = lc[{1,1,1,1,1,1,-8}, -2/3, -1];
M43 = CMd /. d -> 4/3 /. kinNum;
Print["R(4/3) 可逆? det != 0: ", Det[M43] =!= 0, "  |R(4/3)^T p| = ", Norm[N[Transpose[M43] . p23m]],
      "  ⟹ ", If[Norm[N[Transpose[M43] . p23m]] > 10^-6, "不吸收 → 传播 (强制伙伴在 4/3)", "吸收"]];

Print["\n[4] 与 d0=4 的嵌套对照: 分数零点无 r2 层, r1/r0 不嵌套"];
Print["d0=4:   span(r2)=2 < span(r1)=8 < span(r0)=14 < ker 19 (嵌套)"];
Print["d0=4/3: span(r1)=? span(r0)=? 联合=? (r1 ⊄ r0)"];
Print["d0=2/3: span(r1)=? (简单极点, 无 r2)"];
Print["结束"];
