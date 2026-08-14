(* tb123_frac_analyze.wl — 只用已保存的 rank5/6 规则做 8/3、10/3 吸收分析 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_frac_rules.mx"];   (* {rules, masters} *)
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
CMd = CM /. normD;

rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lcoef[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;

Print["[1] d*=8/3: 本征值 + 核支撑 + rank6@2/3 吸收"];
M83k = CMd /. d -> 8/3 /. kinNum;
Print["nullity R(8/3)^T = ", Length[NullSpace[Transpose[M83k]]], "  秩 = ", MatrixRank[M83k]];
ev83 = Eigenvalues[N[M83k, 60]];
Print["零本征值数 = ", Count[ev83, _?(Abs[#] < 10^-20 &)], " (一阶, 容量 1)"];
K83 = NullSpace[Transpose[M83k]];
Do[Print["  ker v", i, " 支撑: ", Position[K83[[i]], _?(# =!= 0 &)][[All, 1]]], {i, Length[K83]}];
p23 = lcoef[{1,1,1,1,1,1,-6}, 2/3, -1];
ex23 = Together[Transpose[M83k] . p23] === ConstantArray[0, 22];
Print["rank6@2/3: 极点阶 = ", If[Max[Abs[lcoef[{1,1,1,1,1,1,-6}, 2/3, -2]]] > 10^-9, 2, 1],
      "  |R(8/3)^T p| = ", Norm[N[Transpose[M83k] . p23]],
      "  精确 0: ", ex23, "  ⟹ ", If[ex23, "吸收 ✓ (sp=8/3 湮灭)", "不吸收"]];

Print["[2] d*=10/3: 本征值 + 核支撑 + rank5/rank6@4/3 吸收"];
M103k = CMd /. d -> 10/3 /. kinNum;
Print["nullity R(10/3)^T = ", Length[NullSpace[Transpose[M103k]]], "  秩 = ", MatrixRank[M103k]];
ev103 = Eigenvalues[N[M103k, 60]];
Print["零本征值数 = ", Count[ev103, _?(Abs[#] < 10^-20 &)], " (一阶, 容量 1)"];
K103 = NullSpace[Transpose[M103k]];
Do[Print["  ker v", i, " 支撑: ", Position[K103[[i]], _?(# =!= 0 &)][[All, 1]]], {i, Length[K103]}];
p43a = lcoef[{1,1,1,1,1,1,-5}, 4/3, -1];
p43b = lcoef[{1,1,1,1,1,1,-6}, 4/3, -1];
exa = Together[Transpose[M103k] . p43a] === ConstantArray[0, 22];
exb = Together[Transpose[M103k] . p43b] === ConstantArray[0, 22];
Print["rank5@4/3: |R(10/3)^T p| = ", Norm[N[Transpose[M103k] . p43a]],
      "  精确 0: ", exa, "  ⟹ ", If[exa, "吸收 ✓", "不吸收"]];
Print["rank6@4/3: |R(10/3)^T p| = ", Norm[N[Transpose[M103k] . p43b]],
      "  精确 0: ", exb, "  ⟹ ", If[exb, "吸收 ✓", "不吸收"]];

Print["[3] ker(8/3) 与 ker(10/3) 的几何关系"];
Print["dim(ker8/3 ∩ ker10/3) = ", Length[NullSpace[Transpose[Join[N[K83], N[K103]]]]]];
Print["dim span(ker8/3 ∪ ker10/3) = ", MatrixRank[Join[N[K83], N[K103]]]];
Print["rank6@2/3 残量完全在 ker8/3 内: ",
      Norm[N[Transpose[N[K83]] . (PseudoInverse[N[K83] . Transpose[N[K83]]] . N[K83] . p23)] - N[p23]] < 10^-6];
Print["rank5@4/3 残量完全在 ker10/3 内: ",
      Norm[N[Transpose[N[K103]] . (PseudoInverse[N[K103] . Transpose[N[K103]]] . N[K103] . p43a)] - N[p43a]] < 10^-6];
Print["结束"];
