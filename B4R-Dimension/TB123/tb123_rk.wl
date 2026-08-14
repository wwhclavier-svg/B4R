(* tb123_rk.wl — 每个 det R 零点: R_k 分解 + r1/r2 与 ker R_0^T 的对齐 + 零点/极点贡献区分 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
allR = rules;
Get["tb123_fracspan_rules.mx"];
allR = DeleteDuplicates[Join[allR, allRules]];
Get["tb123_rank34_rules.mx"];
allR = DeleteDuplicates[Join[allR, newRules]];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
CMd = CM /. normD;
rulesF[nu_] := First[Select[allR, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lc[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;

(* R 在 sp 的 Laurent 系数: Res = R_{-1}, R0 = R_0, R1 = R_1 (逐元素 Limit) *)
Rcoef[sp_, k_] := Module[{el},
  el = Table[Quiet[Series[CMd[[i, j]] /. kinNum, {d, sp, 3}]], {i, 22}, {j, 22}];
  Table[If[Head[el[[i, j]]] === SeriesData, SeriesCoefficient[el[[i, j]], k], 0],
    {i, 22}, {j, 22}]];
inKer[v_, M_] := Together[M . v] === ConstantArray[0, 22] || Norm[N[M . v]] < 10^-6;

Print["================================================================"];
Print["[A] 正则 det R 零点 (R0 = R(d*)): r1/r2 是否对齐 ker R_0^T"];
Print["================================================================"];
(* 各 (d0, sp) 对与携带者 *)
pairs = {{2/3, 8/3, {{1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8}}},
         {4/3, 10/3, {{1,1,1,1,1,1,-5}, {1,1,1,1,1,1,-6}, {1,1,1,1,1,1,-7}, {1,1,1,1,1,1,-8}, {2,1,1,1,1,1,-6}}},
         {3, 5, {{1,1,1,1,1,1,-1}, {2,1,1,1,1,1,-1}}},
         {1, 3, {{1,1,1,1,1,1,-3}}}};
Do[pp = pairs[[k]];
  d0 = pp[[1]]; sp = pp[[2]]; nus = pp[[3]];
  R0 = CMd /. d -> sp /. kinNum;
  nullR0 = Length[NullSpace[Transpose[R0]]];
  Print["sp=", sp, " (d0=", d0, "): R0=R(", sp, "), nullity(R_0^T)=", nullR0];
  Do[nu = nus[[i]];
    r1 = lc[nu, d0, -1];
    r2 = lc[nu, d0, -2];
    Print["   ", ToString[nu], ": r1 ∈ ker R_0^T? ", inKer[r1, Transpose[R0]],
          If[Max[Abs[r2]] > 10^-6, "   r2 ∈ ker? " <> ToString[inKer[r2, Transpose[R0]]], ""]],
    {i, Length[nus]}],
  {k, Length[pairs]}];

Print["\n================================================================"];
Print["[B] 元素极点 sp=4 (det 8 阶零点 ∩ R 极点): R_k 分解 + 零点/极点贡献区分"];
Print["================================================================"];
Res4 = Rcoef[4, -1];
R04 = Rcoef[4, 0];
R14 = Rcoef[4, 1];
Print["Res[R,4] 秩 = ", MatrixRank[Res4], "  nullity(Res^T) = ", Length[NullSpace[Transpose[Res4]]]];
Print["R_0(4) 秩 = ", MatrixRank[R04], "  nullity(R_0^T) = ", Length[NullSpace[Transpose[R04]]]];
Print["R_1(4) 秩 = ", MatrixRank[R14]];
(* rank2@2 的残量 *)
r1_2 = lc[{1,1,1,1,1,1,-2}, 2, -1];
Print["rank2@2 r1: ∈ ker Res^T? ", inKer[r1_2, Transpose[Res4]],
      "   ∈ ker R_0^T? ", inKer[r1_2, Transpose[R04]]];
Print["⟹ d=4 处残量对齐 Res^T(极点贡献), 不对齐 R_0^T(零点贡献, 因 R_0 可逆)"];

Print["\n================================================================"];
Print["[C] 元素极点 sp=6 (非 det 零点): corner@4 的 r1, r2 对齐"];
Print["================================================================"];
Res6 = Rcoef[6, -1];
R06 = Rcoef[6, 0];
Print["Res[R,6] nullity(Res^T) = ", Length[NullSpace[Transpose[Res6]]],
      "  nullity(R_0^T) = ", Length[NullSpace[Transpose[R06]]]];
r1c = lc[{1,1,1,1,1,1,0}, 4, -1];
r2c = lc[{1,1,1,1,1,1,0}, 4, -2];
Print["corner@4: r1 ∈ ker Res^T? ", inKer[r1c, Transpose[Res6]],
      "   r2 ∈ ker Res^T? ", inKer[r2c, Transpose[Res6]],
      "   r1 ∈ ker R_0^T? ", inKer[r1c, Transpose[R06]]];

Print["\n================================================================"];
Print["[D] 共振点区分: d=4 的零点贡献在哪? (det 8 阶零点 ⟹ R_1..R_7 退化)"];
Print["================================================================"];
Do[k0 = kl[[1]];
  rk = Rcoef[4, k0];
  Print["  R_", k0, "(4): 秩 = ", MatrixRank[rk], "  nullity(R_", k0, "^T) = ",
        Length[NullSpace[Transpose[rk]]]],
  {kl, {{1}, {2}, {3}, {4}, {5}, {6}, {7}, {8}}}];

Print["\n================================================================"];
Print["[E] 交叉零点: 残量空间在多个 det 零点核上的投影 (区分各零点贡献)"];
Print["================================================================"];
K83 = NullSpace[Transpose[CMd /. d -> 8/3 /. kinNum]];
K103 = NullSpace[Transpose[CMd /. d -> 10/3 /. kinNum]];
K5 = NullSpace[Transpose[CMd /. d -> 5 /. kinNum]];
K3 = NullSpace[Transpose[CMd /. d -> 3 /. kinNum]];
r23 = lc[{1,1,1,1,1,1,-6}, 2/3, -1];   (* d0=2/3, sp=8/3 *)
r43 = lc[{1,1,1,1,1,1,-5}, 4/3, -1];   (* d0=4/3, sp=10/3 *)
proj[v_, K_] := Norm[N[Transpose[N[K]] . (PseudoInverse[N[K] . Transpose[N[K]]] . N[K] . v)]]/Norm[N[v]];
Print["r1(2/3) 在 ker8/3 上投影 = ", proj[r23, K83], " (应≈1, 归属 8/3 零点)",
      "  在 ker10/3 上投影 = ", proj[r23, K103], "  在 ker5 上投影 = ", proj[r23, K5]];
Print["r1(4/3) 在 ker10/3 上投影 = ", proj[r43, K103], " (应≈1, 归属 10/3 零点)",
      "  在 ker8/3 上投影 = ", proj[r43, K83], "  在 ker5 上投影 = ", proj[r43, K5]];
Print["r1(4/3) 在 ker3 上投影 = ", proj[r43, K3], "  (d=3 是 24 阶零点, 18 维核)"];
Print["\n结束"];
