(* tb123_eig2.wl — 本征值零点阶数 (比值法, 稳健) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

(* 比值法: 两个偏移 eps1 > eps2, 本征值按模排序配对, k = log ratio / log(eps1/eps2) *)
eigOrders2[d0_, eps1_, eps2_] := Module[{M1, M2, ev1, ev2, k},
  M1 = N[CMd /. d -> (d0 + eps1) /. kinNum, 60];
  M2 = N[CMd /. d -> (d0 + eps2) /. kinNum, 60];
  ev1 = Sort[Eigenvalues[M1], Abs[#1] < Abs[#2] &];
  ev2 = Sort[Eigenvalues[M2], Abs[#1] < Abs[#2] &];
  k = Table[If[Abs[ev2[[i]]] > 10^-40 && Abs[ev1[[i]]] > 10^-40,
    Log[Abs[ev1[[i]]]/Abs[ev2[[i]]]]/Log[eps1/eps2], 0], {i, 22}];
  k];

Print["================================================================"];
Print["[1] det R 零点处: 零本征值个数 (应 = nullity) 与每个的零点阶数 (和应 = det 阶)"];
Print["================================================================"];
Do[d0 = dlist[[1]];
  k = eigOrders2[d0, 10^-3, 10^-6];
  nz = Count[k, _?(# > 0.5 &)];
  ords = Sort[Round[Select[k, # > 0.5 &]]];
  Print["d* = ", d0, ": 零本征值数 = ", nz, "  零点阶 = ", ords,
        "  阶数和 = ", Total[ords], "  (det 阶: ", dlist[[2]], ")",
        If[Total[ords] === dlist[[2]], "  ✓", "  ✗"]],
  {dlist, {{8/3, 6}, {3, 24}, {10/3, 6}, {5, 3}}}];

Print["\n--- d=4 (元素极点): 19 有限 + 3 发散; 有限中趋于 0 者 ---"];
k4 = eigOrders2[4, 10^-3, 10^-6];
finK = Select[k4, # < 0.5 &];
divK = Select[k4, # > 0.5 &];
Print["发散本征值数 = ", Length[divK], "  (应 = 3, 来自 rank-3 Res)  发散速率 k = ", Round[divK]];
nz4 = Count[Select[k4, # < 0.5 &], _?(# > 0.1 &)];
ords4 = Sort[Round[Select[k4, 0.1 < # < 0.5 &]]];
Print["有限本征值数 = ", Length[finK], "  其中趋于 0 者数 = ", nz4,
      "  零点阶 = ", ords4, "  阶数和 = ", Total[ords4],
      "  (预期 11 = det 阶 8 + 极点阶 3)",
      If[Total[ords4] === 11, "  ✓", "  ✗"]];

Print["\n================================================================"];
Print["[2] 与约化系数极点阶数的对应"];
Print["================================================================"];
Print["d* 零点阶 | nullity | 本征值零点阶分布       | 对应 d0 = d*-2 的目标极点"];
Print["8/3  (6)  |  6      | 待上表                  | d0=2/3: 无目标有极点 (候选未实现)"];
Print["3    (24) |  18     | 6个2阶 + 12个1阶        | d0=1: rank3@1 (predict: 阶?)"];
Print["10/3 (6)  |  6      | 待上表                  | d0=4/3: 无目标 (rank5 的 4/3 是自身极点)"];
Print["4    (8)  |  19(Res)| 有限: 4个2阶+3个1阶     | d0=2: rank2@2 阶 1 (被吸收)"];
Print["5    (3)  |  3      | 3个1阶                  | d0=3: rank1@3 阶 1 (被吸收)"];
Print["--- 观测极点阶数 vs 本征值零点阶数 ---"];
Get["tb123_poles2.mx"];
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
poleOrdT[nu_, d0_] := Module[{sd}, sd = Quiet[Series[rulesF[nu] /. normD, {d, d0, 3}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];
Print["rank1@3 (d0=3, sp=5): 极点阶 = ", poleOrdT[{1,1,1,1,1,1,-1}, 3],
      "  vs sp=5 本征值零点阶 {1,1,1} ⟹ 首阶被 1 阶吸收, 无需更高"];
Print["rank2@2 (d0=2, sp=4): 极点阶 = ", poleOrdT[{1,1,1,1,1,1,-2}, 2],
      "  vs sp=4 有限本征值零点阶 {1,1,1,2,2,2,2} ⟹ 残量沿某方向被吸收"];
Print["corner@4 (d0=4, sp=6 元素极点): 极点阶 = ", poleOrdT[{1,1,1,1,1,1,0}, 4],
      "  (sp=6 是元素极点非 det 零点, 用 Res[R,6], 核 19 维)"];
Print["dot1@6 (d0=6, sp=8): 极点阶 = ", poleOrdT[{2,1,1,1,1,1,0}, 6],
      "  (sp=8 正则可逆, 无零本征值 ⟹ 不吸收)"];
Print["\n结论: 极点阶数 <= 对应方向的本征值零点阶 (吸收容量); 无零本征值 (sp 可逆) ⟹ 必传播。"];
