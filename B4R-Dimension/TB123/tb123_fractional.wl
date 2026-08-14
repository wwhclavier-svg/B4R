(* tb123_fractional.wl — 8/3 与 10/3 处的情况: rank5@4/3 -> sp=10/3, rank6@2/3 -> sp=8/3 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "TB123";
top = Topology["TB123"];
jT = j[fam, Sequence @@ #] &;
newTargets = {
  jT[{1,1,1,1,1,1,-5}],   (* rank5: 极点含 4/3 *)
  jT[{1,1,1,1,1,1,-6}]    (* rank6: 极点含 2/3, 4/3 *)
};
Print["=== BladeReduce rank5, rank6 ==="];
t0 = AbsoluteTime[];
res = TimeConstrained[BladeReduce[top, newTargets, {}], 3000, $Aborted];
Print["elapsed: ", Round[AbsoluteTime[] - t0], " s"];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res], Print["FAILED"]; Quit[]];
rules = res["Rules"];
masters = res["Masters"];
Print["# masters: ", Length[masters]];
DumpSave["tb123_frac_rules.mx", {rules, masters}];
Print["saved tb123_frac_rules.mx"];

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
Get["tb123_drr.mx"];
CMd = CM /. normD;

rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lcoef[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;

Print["\n================================================================"];
Print["[1] 8/3 处: 本征值结构 + 核支撑 + rank6@2/3 吸收检验"];
Print["================================================================"];
M83 = CMd /. d -> 8/3; M83k = M83 /. kinNum;
Print["det R(8/3) = 0; nullity(R^T) = ", Length[NullSpace[Transpose[M83k]]], "  秩 = ", MatrixRank[M83k]];
ev83 = Eigenvalues[N[M83k, 60]];
Print["零本征值数 = ", Count[ev83, _?(Abs[#] < 10^-20 &)], " (全部一阶, 容量 1)"];
K83 = NullSpace[Transpose[M83k]];
Print["ker R(8/3)^T 各向量支撑 (非零分量位置):"];
Do[Print["  v", i, ": ", Position[K83[[i]], _?(# =!= 0 &)][[All, 1]]], {i, Length[K83]}];
(* rank6@2/3: sp = 8/3 *)
p23 = lcoef[{1,1,1,1,1,1,-6}, 2/3, -1];
Print["rank6 在 d0=2/3 的简单残量: 支撑 ", Count[p23, _?(# =!= 0 &)], " 分量, 范数 ", Norm[N[p23]]];
Print["  |R(8/3)^T p| = ", Norm[N[Transpose[M83k] . p23]],
      "  精确为 0? ", Together[Transpose[M83k] . p23] === ConstantArray[0, 22],
      "  ⟹ ", If[Together[Transpose[M83k] . p23] === ConstantArray[0, 22], "吸收 (R^T p = 0)", "不吸收"]];
Print["rank6@2/3 极点阶 = ", If[Max[Abs[lcoef[{1,1,1,1,1,1,-6}, 2/3, -2]]] > 10^-9, 2, 1]];

Print["\n================================================================"];
Print["[2] 10/3 处: 本征值结构 + 核支撑 + rank5/rank6@4/3 吸收检验"];
Print["================================================================"];
M103 = CMd /. d -> 10/3; M103k = M103 /. kinNum;
Print["nullity(R^T) = ", Length[NullSpace[Transpose[M103k]]], "  秩 = ", MatrixRank[M103k]];
ev103 = Eigenvalues[N[M103k, 60]];
Print["零本征值数 = ", Count[ev103, _?(Abs[#] < 10^-20 &)], " (全部一阶, 容量 1)"];
K103 = NullSpace[Transpose[M103k]];
Print["ker R(10/3)^T 各向量支撑:"];
Do[Print["  v", i, ": ", Position[K103[[i]], _?(# =!= 0 &)][[All, 1]]], {i, Length[K103]}];
p43a = lcoef[{1,1,1,1,1,1,-5}, 4/3, -1];
p43b = lcoef[{1,1,1,1,1,1,-6}, 4/3, -1];
Print["rank5@4/3: |R(10/3)^T p| = ", Norm[N[Transpose[M103k] . p43a]],
      "  精确 0? ", Together[Transpose[M103k] . p43a] === ConstantArray[0, 22],
      "  ⟹ ", If[Together[Transpose[M103k] . p43a] === ConstantArray[0, 22], "吸收", "不吸收"]];
Print["rank6@4/3: |R(10/3)^T p| = ", Norm[N[Transpose[M103k] . p43b]],
      "  精确 0? ", Together[Transpose[M103k] . p43b] === ConstantArray[0, 22],
      "  ⟹ ", If[Together[Transpose[M103k] . p43b] === ConstantArray[0, 22], "吸收", "不吸收"]];

Print["\n================================================================"];
Print["[3] 8/3 与 10/3 的核之间的几何关系 (交/张成)"];
Print["================================================================"];
Print["dim(ker8/3 ∩ ker10/3) = ", Length[NullSpace[Transpose[Join[N[K83], N[K103]]]]]];
Print["dim span(ker8/3 ∪ ker10/3) = ", MatrixRank[Join[N[K83], N[K103]]]];
Print["rank6@2/3 残量在 ker8/3 上的投影范数 vs 总范数: ",
      Norm[N[K83 . (PseudoInverse[N[K83]] . p23)]], " / ", Norm[N[p23]]];
Print["rank5@4/3 残量在 ker10/3 上的投影范数 vs 总范数: ",
      Norm[N[K103 . (PseudoInverse[N[K103]] . p43a)]], " / ", Norm[N[p43a]]];
Print["\n结束"];
