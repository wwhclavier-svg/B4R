(* tb123_theory.wl — TB123 结果的理论检验:
   1) sp=8 之谜: R(8) 是否奇异 / 是否有元素极点被漏扫
   2) Sdet 运动学无关性: det R 分子 d-根 在多个运动学点是否不变
   3) dot 链极点阶数: corner@4 -> dot1@6 -> dot2@8 是否满足"元素极点处传播 +1 阶放大"
   4) rank 链极点阶数: rank1@3, rank2@2
   5) 残量几何: d0=4 的全部残量是否落在 Res[R,6]^T 的行空间 (秩 3) — "驱动"而非"泛型"
   6) 残量方向通用性: 同一 d0 不同目标的残量方向是否 (近似) 相同
*)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

Print["================================================================"];
Print["[1] sp=8 之谜: R(8) 的核与 det"];
Print["================================================================"];
M8 = CMd /. d -> 8;
M8k = M8 /. kinNum;
Print["R(8) 含 Indeterminate/Infinity: ", !FreeQ[M8k, Indeterminate | DirectedInfinity]];
Print["det R(8) (exact) = ", Det[M8k]];
ns8 = Quiet[NullSpace[Transpose[M8k]]];
Print["NullSpace[R(8)^T] exact: length=", Length[ns8]];
If[Length[ns8] > 0, Print["  vector: ", ns8[[1]]]];
(* 全元素在 d=8 的极点阶数 *)
poleOrder[expr_, d0_] := Module[{sd}, sd = Quiet[Series[expr, {d, d0, 2}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];
po8 = Flatten[Table[poleOrder[CMd[[i, j]] /. kinNum, 8], {i, 22}, {j, 22}]];
Print["元素极点阶数@8 直方图: ", Tally[po8]];
po6 = Flatten[Table[poleOrder[CMd[[i, j]] /. kinNum, 6], {i, 22}, {j, 22}]];
Print["元素极点阶数@6 直方图: ", Tally[po6]];
(* R(8) 的行列式因子 *)
detR8 = Det[M8k];
Print["det R(8) 因子: ", Factor[detR8]];

Print["\n================================================================"];
Print["[2] Sdet 运动学无关性: 三个运动学点的 det R 分子 d-根"];
Print["================================================================"];
numRoots[poly_, var_] := Module[{fl, roots, fac, sol},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i, 1]]; If[FreeQ[fac, var], Continue[]];
    sol = Quiet[Solve[fac == 0, var]];
    Do[If[NumericQ[d /. sol[[j]]], AppendTo[roots, d /. sol[[j]]]], {j, Length[sol]}],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
Do[pt = pts[[1]];
  detRpt = Together[Det[CMd] /. pt];
  Print["kin ", pt, ": detR num d-roots = ", numRoots[Numerator[detRpt], d],
    "   den d-roots = ", numRoots[Denominator[detRpt], d]],
  {pts, {{ {s -> 3, s1 -> 2, s2 -> 4} }, { {s -> 5, s1 -> 7, s2 -> 11} }, { {s -> 2, s1 -> 3, s2 -> 5} }, { {s -> 7, s1 -> 3, s2 -> 4} }}}];

Print["\n================================================================"];
Print["[3] dot 链极点阶数 (放大假设: 元素极点处传播 +1 阶)"];
Print["================================================================"];
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
po[nu_, d0_] := poleOrder[rulesF[nu] /. normD, d0];
Print["corner j[1,1,1,1,1,1,0]   @4: 阶 = ", po[{1,1,1,1,1,1,0}, 4]];
Print["dot1  j[2,1,1,1,1,1,0]   @4: 阶 = ", po[{2,1,1,1,1,1,0}, 4],
      "   @6: 阶 = ", po[{2,1,1,1,1,1,0}, 6]];
Print["dot1  j[1,2,1,1,1,1,0]   @4: 阶 = ", po[{1,2,1,1,1,1,0}, 4]];
Print["dot2  j[1,1,1,1,2,2,0]   @4: 阶 = ", po[{1,1,1,1,2,2,0}, 4],
      "   @6: 阶 = ", po[{1,1,1,1,2,2,0}, 6], "   @8: 阶 = ", po[{1,1,1,1,2,2,0}, 8]];
Print["dot1  j[1,1,2,1,1,1,0]   @6: 阶 = ", po[{1,1,2,1,1,1,0}, 6]];

Print["\n================================================================"];
Print["[4] rank 链极点阶数"];
Print["================================================================"];
Print["rank1 j[1,1,1,1,1,1,-1]  @3: 阶 = ", po[{1,1,1,1,1,1,-1}, 3],
      "   @4: 阶 = ", po[{1,1,1,1,1,1,-1}, 4]];
Print["rank2 j[1,1,1,1,1,1,-2]  @2: 阶 = ", po[{1,1,1,1,1,1,-2}, 2],
      "   @4: 阶 = ", po[{1,1,1,1,1,1,-2}, 4]];

Print["\n================================================================"];
Print["[4b] 极点阶数平衡检验 (corner@4 -> dot1@6 的传播机制)"];
Print["================================================================"];
(* corner 在 4 的首阶残量 r2 与简单残量 r1 *)
coeffs[nu_] := Coefficient[rulesF[nu], #] & /@ effR;
cornerC = coeffs[{1,1,1,1,1,1,0}];
r2 = Table[SeriesCoefficient[Series[cornerC[[i]] /. normD, {d, 4, 2}], -2], {i, 22}];
r1 = Table[Quiet[Residue[cornerC[[i]] /. normD, {d, 4}]], {i, 22}];
Print["corner r2 (leading, (d-4)^-2 coeff) 非零分量: ", Position[r2, _?(# =!= 0 &)]];
Print["corner r1 (simple residue) 非零分量: ", Position[r1, _?(# =!= 0 &)]];
Res6 = Quiet[Limit[(d - 6) CMd, d -> 6]] /. kinNum;
Print["Res[R,6]^T r2 = ", Norm[Res6 . r2] // N, "   (0 = 首阶被吸收)"];
Print["Res[R,6]^T r1 = ", Norm[Res6 . r1] // N, "   (0 = 简单残量被吸收)"];
(* 检查 R0^T r2 + Res6^T r1 组合 *)
R0 = Quiet[Limit[CMd - Res6/(d - 6), d -> 6]] /. kinNum;
Print["(Res6^T r1 + R0^T r2) 范数 = ", Norm[Res6 . r1 + R0 . r2] // N];
(* dot1@6 -> dot2@8 同样的检验 *)
d1C = coeffs[{2,1,1,1,1,1,0}];
q1 = Table[Quiet[Residue[d1C[[i]] /. normD, {d, 6}]], {i, 22}];
R8lim = Quiet[Limit[CMd, d -> 8]] /. kinNum;
Print["R(8) (极限) 可逆: ", Det[R8lim] =!= 0, "  det(8) 范数: ", Abs[Det[R8lim]] // N];
Print["R(8)^T q1 范数 = ", Norm[R8lim . q1] // N, "   (0 = 被吸收; R 可逆则必非 0)"];
d2C = coeffs[{1,1,1,1,2,2,0}];
q1b = Table[Quiet[Residue[d2C[[i]] /. normD, {d, 6}]], {i, 22}];
Print["dot2@6 简单残量 q1b, R(8)^T q1b 范数 = ", Norm[R8lim . q1b] // N];

Print["\n================================================================"];
Print["[5] 残量几何: d0=4 残量 vs Res[R,6]^T 的行空间 (秩?)"];
Print["================================================================"];
Res6 = Quiet[Limit[(d - 6) CMd, d -> 6]] /. kinNum;
Print["Res[R,6] 秩 = ", MatrixRank[Res6], "  (22 阶, 若秩=3 则行空间=核的正交补)"];
resvec[nu_, d0_] := Module[{expr, coeffs},
  expr = rulesF[nu];
  coeffs = Coefficient[expr, #] & /@ effR;
  Table[Quiet[Residue[coeffs[[i]] /. normD, {d, d0}]], {i, Length[effR]}]];
d0poles = {{1,1,1,1,1,1,0}, {2,1,1,1,1,1,0}, {1,2,1,1,1,1,0}, {1,1,2,1,1,1,0},
           {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0}, {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0},
           {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0}, {1,1,1,1,1,1,-1}, {1,1,1,1,1,1,-2},
           {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1}};
res4 = Table[resvec[d0poles[[k]], 4], {k, Length[d0poles]}];
Print["#d0=4 残量向量: ", Length[res4] - Count[res4, _?(AllTrue[#, # === 0 &] &)]];
res4nz = Select[res4, ! AllTrue[#, # === 0 &] &];
rankRes4 = MatrixRank[N[res4nz]];
Print["残量矩阵 (Numeric, 去零行) 秩 = ", rankRes4];
(* 残量是否落在 Res[R,6]^T 行空间: 检验 rank 是否被行空间压缩 *)
rowsp = N[Res6];
comp = NullSpace[Transpose[rowsp]];  (* ker Res[R,6]^T, 维 19 *)
Print["ker Res[R,6]^T 维数 = ", Length[comp]];
perp = Table[If[AllTrue[comp[[j]] . res4nz[[i]], Abs[#] < 10^-6 &], "in-ker", "not"], 
  {i, Length[res4nz]}];
(* 每个残量与 ker 基向量的内积 *)
inKerCnt = 0;
Do[prods = Table[comp[[j]] . res4nz[[i]], {j, Length[comp]}];
  If[AllTrue[prods, Abs[#] < 10^-6 &], inKerCnt++],
  {i, Length[res4nz]}];
Print["d0=4 残量中落在 ker Res[R,6]^T 的个数: ", inKerCnt, "/", Length[res4nz]];

Print["\n================================================================"];
Print["[6] 残量方向通用性: 同一 d0 残量两两夹角 (dot=0/1/2 目标)"];
Print["================================================================"];
dirs = Normalize /@ N[res4nz];
Do[Do[If[i < j,
  Print["cos(", i, ",", j, ") = ", dirs[[i]] . dirs[[j]]]],
  {j, i + 1, Min[Length[dirs], 4]}], {i, 1, Min[Length[dirs], 4]}];
Print["================================================================"];
Print["理论检验结束"];
