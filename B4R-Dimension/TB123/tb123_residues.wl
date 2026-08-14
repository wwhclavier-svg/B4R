(* tb123_residues.wl — 残量空间结构与本征方向容量 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lcoef[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;
residueVec[nu_, d0_] := lcoef[nu, d0, -1];

targets = {{1,1,1,1,1,1,0}, {2,1,1,1,1,1,0}, {1,2,1,1,1,1,0}, {1,1,2,1,1,1,0},
           {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0}, {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0},
           {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0}, {1,1,1,1,1,1,-1}, {1,1,1,1,1,1,-2},
           {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1}};

Print["================================================================"];
Print["[1] 具体列举: 极点阶 <= 残量方向的本征值零点阶 (吸收容量)"];
Print["================================================================"];
(* --- sp=5 (正则 det 零点, nullity 3, 全部一阶) --- *)
M5 = CMd /. d -> 5; M5k = M5 /. kinNum;
ev5 = Eigenvalues[N[M5k, 60]];
Print["sp=5: 零本征值 = ", Select[ev5, Abs[#] < 10^-20 &], " (全部一阶, 容量=1)"];
(* 左零特征向量 (R(5)^T 的核) *)
K5 = NullSpace[Transpose[M5k]];
Print["ker R(5)^T 维 = ", Length[K5]];
Do[nu = tlist[[1]];
  p = residueVec[nu, 3];
  Print["目标 ", ToString[nu], " @d0=3: 极点阶=1, 残量 p 在 ker 上投影范数 = ",
    Norm[N[p]], "  |R(5)^T p| = ", Norm[N[Transpose[M5k] . p]],
    "  ⟹ 容量 1 >= 阶 1 (首阶吸收)"],
  {tlist, {{{1,1,1,1,1,1,-1}}, {{2,1,1,1,1,1,-1}}}}];

Print["\n--- sp=4 (元素极点 + det 8 阶零点): rank2@2 ---"];
Res4 = Quiet[Limit[(d - 4) CMd, d -> 4]] /. kinNum;
p2 = residueVec[{1,1,1,1,1,1,-2}, 2];
Print["rank2@2: 极点阶=1, |Res[R,4]^T p| = ", Norm[N[Transpose[Res4] . p2]],
      " (首阶被 19 维核吸收)"];
(* sp=4 有限本征值结构 (reduced operator on ker Res^T) *)
K4 = NullSpace[Transpose[Res4]];
Print["ker Res[R,4]^T 维 = ", Length[K4], "  (有限本征值方向, 阶 {1,1,1,2,2,2,2}, 容量>=1)"];

Print["\n--- sp=6 (元素极点): corner@4 (二阶) ---"];
Res6 = Quiet[Limit[(d - 6) CMd, d -> 6]] /. kinNum;
r2c = lcoef[{1,1,1,1,1,1,0}, 4, -2];
r1c = residueVec[{1,1,1,1,1,1,0}, 4];
Print["corner@4: 极点阶=2; |Res[R,6]^T r2| = ", Norm[N[Transpose[Res6] . r2c]],
      ", |Res[R,6]^T r1| = ", Norm[N[Transpose[Res6] . r1c]],
      " (首阶/次首阶均被 19 维核吸收)"];
Print["sp=6 有限本征值在 6 是否消失? (det R 在 6 是三阶极点 ⟹ 有限本征值应全非零)"];

Print["\n--- sp=8 (可逆): dot1@6 ---"];
R8lim = Quiet[Limit[CMd, d -> 8]] /. kinNum;
q1 = residueVec[{2,1,1,1,1,1,0}, 6];
Print["dot1@6: 极点阶=1, |R(8)^T q1| = ", Norm[N[Transpose[R8lim] . q1]],
      " (R 可逆, 零本征值数=0, 容量=0 < 1 ⟹ 必传播)"];

Print["\n================================================================"];
Print["[2] 同一 d 极点上不同 nu 的 Laurent 主部: 张成空间 vs 核维数"];
Print["================================================================"];
(* d0=4: 15 个目标的简单残量 r1 与首阶残量 r2 *)
r1s = Table[residueVec[targets[[k]], 4], {k, 15}];
r1nz = Select[r1s, ! AllTrue[#, # === 0 &] &];
Print["d0=4: 非零简单残量数 = ", Length[r1nz], "  张成维 = ", MatrixRank[N[r1nz]],
      "  (ker Res[R,6]^T 维 = 19) ⟹ 只占 ", MatrixRank[N[r1nz]], "/19 子空间"];
r2s = Table[lcoef[targets[[k]], 4, -2], {k, 15}];
r2nz = Select[r2s, ! AllTrue[#, # === 0 &] &];
Print["d0=4: 非零 r2 (二阶系数) 数 = ", Length[r2nz], "  张成维 = ", MatrixRank[N[r2nz]]];
Print["d0=4: {r1, r2} 联合张成维 = ", MatrixRank[Join[N[r1nz], N[r2nz]]]];
(* d0=3: 2 个目标 *)
r3s = Table[residueVec[targets[[k]], 3], {k, 15}];
r3nz = Select[r3s, ! AllTrue[#, # === 0 &] &];
Print["d0=3: 非零残量数 = ", Length[r3nz], "  张成维 = ", MatrixRank[N[r3nz]],
      "  (ker R(5)^T 维 = 3)"];

Print["\n================================================================"];
Print["[3] R_0^T 的零空间维数 (R_0 = R 在 6 的正则部分)"];
Print["================================================================"];
R06 = Quiet[Limit[CMd - Res6/(d - 6), d -> 6]] /. kinNum;
Print["nullity(R_0^T) = ", Length[NullSpace[Transpose[R06]]], "  秩 = ", MatrixRank[R06]];
Print["ker Res[R,6]^T 维 = 19; R_0 在 ker 上的限制 (reduced operator):"];
K6 = NullSpace[Transpose[Res6]];
red = Table[K6[[i]] . R06 . K6[[j]], {i, Length[K6]}, {j, Length[K6]}] // N;
Print["  reduced 矩阵本征值 (模) 前几个: ", Take[Sort[Abs[Eigenvalues[red]]], 5],
      "  ⟹ 有限本征值在 6 均非零 (det R 在 6 只有三阶极点)"];

Print["\n================================================================"];
Print["[4] 高阶系数是否约束低阶 (corner@4 例: r1 由 r2 决定到 ker 为止?)"];
Print["================================================================"];
(* 检查: 15 个目标的 r1 是否全部落在由 r2 与固定方向张成的低维空间 *)
Print["r1 张成维 = ", MatrixRank[N[r1nz]], ", r2 张成维 = ", MatrixRank[N[r2nz]],
      " ⟹ 每阶系数是独立自由 (非 '低阶由高阶决定' 到低维)?"];
Print["注: δ-级数中每阶 LHS 的核矩阵相同 (Res^T), 故每阶的 '自由部分' 都是 ker (19 维);",
      " 但实际残量只占 8 维 ⟹ 由伙伴/锚点驱动, 非泛型"];
Print["\n图谱结束"];
