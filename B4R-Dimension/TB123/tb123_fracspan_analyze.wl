(* tb123_fracspan_analyze.wl — 8/3、10/3 处残量空间: 占满与否 + 嵌套 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_fracspan_rules.mx"];    (* {rules} *)
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
CMd = CM /. normD;

(* 全部目标: 15 原始 + rank5-8 + dot+rank5/6 *)
allTargets = {{1,1,1,1,1,1,0}, {2,1,1,1,1,1,0}, {1,2,1,1,1,1,0}, {1,1,2,1,1,1,0},
  {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0}, {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0},
  {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0}, {1,1,1,1,1,1,-1}, {1,1,1,1,1,1,-2},
  {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1},
  {1,1,1,1,1,1,-5}, {1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8},
  {2,1,1,1,1,1,-5}, {2,1,1,1,1,1,-6}, {2,2,1,1,1,1,-5}};

rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lcoef[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;

poleHas[nu_, d0_] := Module[{ap, den},
  ap = Together[rulesF[nu] /. normD];
  den = Denominator[ap];
  If[den === 1, False, ! FreeQ[FactorList[den], _?(FreeQ[#[[1]], d] === False && (#[[1]] /. d -> d0) === 0 &)]]];

(* 收集在给定 d0 有极点的目标及其各阶残量 *)
collectAt[d0_] := Module[{nus, r1s, r2s, r0s, K},
  nus = Select[allTargets, (Quiet[Check[poleHas[#, d0], False]] === True) &];
  r1s = Select[Table[lcoef[nu, d0, -1], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  r2s = Select[Table[lcoef[nu, d0, -2], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  r0s = Select[Table[lcoef[nu, d0, 0], {nu, nus}], ! AllTrue[#, # === 0 &] &];
  {nus, r1s, r2s, r0s}];

Print["================================================================"];
Print("[1] d0=2/3 (sp=8/3, nullity 6): 残量空间"];
Print["================================================================"];
{nus23, r1_23, r2_23, r0_23} = collectAt[2/3];
Print["在 2/3 有极点的目标数 = ", Length[nus23], ": ", nus23];
Print["  r1 残量数 = ", Length[r1_23], "  张成维 = ", MatrixRank[N[r1_23]];
If[Length[r2_23] > 0, Print["  r2 残量数 = ", Length[r2_23], "  张成维 = ", MatrixRank[N[r2_23]]]];
Print["  r0 (常数项) 张成维 = ", MatrixRank[N[r0_23]];
Print["  ker R(8/3)^T 维 = 6 ⟹ 占满? ", MatrixRank[N[r1_23]] === 6];
Print["  嵌套: span(r1) ⊆ span(r0)? 联合 = ", MatrixRank[Join[N[r1_23], N[r0_23]]]];

Print["\n================================================================"];
Print("[2] d0=4/3 (sp=10/3, nullity 6): 残量空间"];
Print["================================================================"];
{nus43, r1_43, r2_43, r0_43} = collectAt[4/3];
Print["在 4/3 有极点的目标数 = ", Length[nus43], ": ", nus43];
Print["  r1 残量数 = ", Length[r1_43], "  张成维 = ", MatrixRank[N[r1_43]];
If[Length[r2_43] > 0, Print["  r2 残量数 = ", Length[r2_43], "  张成维 = ", MatrixRank[N[r2_43]]]];
Print["  r0 (常数项) 张成维 = ", MatrixRank[N[r0_43]];
Print["  ker R(10/3)^T 维 = 6 ⟹ 占满? ", MatrixRank[N[r1_43]] === 6];
Print["  嵌套: span(r1) ⊆ span(r0)? 联合 = ", MatrixRank[Join[N[r1_43], N[r0_43]]]];

Print["\n================================================================"];
Print("[3] 两个极点处残量的方向关系 (同方向? 正交?)"];
Print["================================================================"];
If[Length[r1_23] > 0 && Length[r1_43] > 0,
  Print["2/3 残量张成维 = ", MatrixRank[N[r1_23]], ", 4/3 残量张成维 = ", MatrixRank[N[r1_43]],
        "  联合张成 = ", MatrixRank[Join[N[r1_23], N[r1_43]]]];
  (* 方向: rank6 同时有 2/3 与 4/3 极点, 比较其两个残量 *)
  p23r6 = lcoef[{1,1,1,1,1,1,-6}, 2/3, -1];
  p43r6 = lcoef[{1,1,1,1,1,1,-6}, 4/3, -1];
  Print["rank6 的 2/3 残量与 4/3 残量 |cos| = ",
        Abs[N[p23r6] . N[p43r6]]/(Norm[N[p23r6]] Norm[N[p43r6]])]];
Print["\n结束"];
