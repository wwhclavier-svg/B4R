(* tb123_atlas.wl — TB123 家族完整图谱: det R / det L / 零点阶数 / 零空间 / 显式系数 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

Print["================================================================"];
Print["[1] det R 的完整因子化 (kin = (3,2,4))"];
Print["================================================================"];
detRnum = Together[Det[CMd] /. kinNum];
Print["det R = ", Factor[detRnum]];
(* 分离 d-因子与运动学因子 *)
fac = FactorList[Numerator[detRnum]];
dfac = Select[fac, ! FreeQ[#[[1]], d] &];
kfac = Select[fac, FreeQ[#[[1]], d] &];
Print["d-因子: ", dfac];
Print["运动学/数值因子: ", kfac];
denfac = FactorList[Denominator[detRnum]];
Print["分母 d-因子: ", Select[denfac, ! FreeQ[#[[1]], d] &]];
Print["分母常数: ", Select[denfac, FreeQ[#[[1]], d] &]];

Print["\n================================================================"];
Print["[2] det R 零点/极点的阶数 (Series) 与零空间维数"];
Print["================================================================"];
poleOrdR[poly_, d0_] := Module[{sd}, sd = Quiet[Series[poly, {d, d0, 4}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];
zeros = {8/3, 3, 10/3, 4, 5};
Do[d0 = zeros[[k]];
  Print["det R 在 d=", d0, ": 阶 = ", poleOrdR[detRnum, d0]],
  {k, Length[zeros]}];
Print["det R 在 d=6 (极点): 阶 = ", poleOrdR[detRnum, 6]];
(* 零空间: 每个零点处 leading-order 对象 *)
Rpt[d0_] := Module[{el},
  (* 若元素在 d0 有极点, 用 Res; 否则直接求值 *)
  el = Table[Quiet[Series[CMd[[i, j]] /. kinNum, {d, d0, 1}]], {i, 22}, {j, 22}];
  If[Max[Table[If[Head[el[[i, j]]] === SeriesData, -el[[i, j, 4]], 0], {i, 22}, {j, 22}]] > 0,
    Quiet[Limit[(d - d0) CMd, d -> d0]] /. kinNum,
    CMd /. d -> d0 /. kinNum]];
Do[d0 = zeros[[k]];
  M0 = Rpt[d0];
  Print["d=", d0, ": nullity(R^T) = ", Length[NullSpace[Transpose[M0]]],
    "   (leading-order 对象 = ", If[Max[Table[If[Head[Quiet[Series[CMd[[i, j]] /. kinNum, {d, d0, 1}]]] === SeriesData, -Quiet[Series[CMd[[i, j]] /. kinNum, {d, d0, 1}]][[4]], 0], {i, 22}, {j, 22}]] > 0, "Res[R,d*]", "R(d*)"], ")",
    "   秩 = ", MatrixRank[M0]],
  {k, Length[zeros]}];
M5 = CMd /. d -> 5 /. kinNum;
Print["d=5 核向量示例 (3 个): ", NullSpace[Transpose[M5]][[1]] // N, " 等"];

Print["\n================================================================"];
Print["[3] det L 结构 (闭合 det L(d) = 1/det R(d+2))"];
Print["================================================================"];
Print["det L 极点 (det R 零点 - 2): ",
  Table[d0 -> poleOrdR[detRnum, d0], {d0, zeros}] /. {x_ -> o_} :> (x - 2) -> o];
Print["det L 零点 (det R 极点 - 2): 4 (阶 3, 来自 det R 在 6 的三阶极点)"];
Print["注: 若 lowering 矩阵可用 (tb123_lowering.mx), 再补 det L 零点处零空间。"];

Print["\n================================================================"];
Print["[4] 高 rank / 高 dot 极点增长汇总 (已有数据 + tb123_predict/growth 结果)"];
Print["================================================================"];
Print["rank 链 (j[1,1,1,1,1,1,-r]): r=1 {3,4}; r=2 {2,4}; r=3 {1,4}; r=4 {0,1,4}; r=5,6 见 growth 日志"];
Print["dot 链: 单链 p1: dot1 {4,6}, dot3 {4,6,8}; 双侧 p5,p6: dot2 {4,6,8}; 2+2 双侧: dot4 {4,6,8,10}"];

Print["\n================================================================"];
Print["[5] 显式约化系数 (Laurent 主部之和) 示例"];
Print["================================================================"];
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
showCoeff[nu_, maxcomp_] := Module[{expr, comps, mi, c, ap},
  expr = rulesF[nu];
  comps = Select[effR, Coefficient[expr, #] =!= 0 &];
  Print["目标 ", ToString[nu], ": 非零系数分量数 = ", Length[comps]];
  Do[mi = comps[[i]];
    c = Coefficient[expr, mi];
    ap = Apart[c /. normD, d];
    Print["  c[", ToString[mi], "] = ", ap],
    {i, Min[maxcomp, Length[comps]]}]];
Print["--- corner j[1,1,1,1,1,1,0] (前 3 个分量) ---"];
showCoeff[{1,1,1,1,1,1,0}, 3];
Print["--- rank2 j[1,1,1,1,1,1,-2] (前 3 个分量) ---"];
showCoeff[{1,1,1,1,1,1,-2}, 3];
Print["--- dot2 双提升 j[1,1,1,1,2,2,0] (前 3 个分量) ---"];
showCoeff[{1,1,1,1,2,2,0}, 3];

Print["\n================================================================"];
Print["[6] det R 零点对 Laurent 系数向量的逐阶约束 (例: sp=4, d0=2)"];
Print["================================================================"];
(* rank2 目标在 d0=2 的 Laurent 系数: p2(一阶) 已验 ∈ ker Res[R,4]^T *)
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lc[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 4}], ord]], {i, 22}] /. kinNum;
T4 = Transpose[Quiet[Limit[(d - 4) CMd, d -> 4]] /. kinNum];
R04 = Quiet[Limit[CMd - Quiet[Limit[(d - 4) CMd, d -> 4]]/(d - 4), d -> 4]] /. kinNum;
p2v = lc[{1,1,1,1,1,1,-2}, 2, -1];
p0v = lc[{1,1,1,1,1,1,-2}, 2, 0];
Print["rank2 在 2 的简单残量 p_{-1}: 支撑 ", Count[p2v, _?(# =!= 0 &)], " 分量"];
Print["δ^{-2} 约束: Res[R,4]^T p_{-1} == 0 ? ", Together[T4 . p2v] === ConstantArray[0, 22],
      "  范数 = ", Norm[N[T4 . p2v]]];
Print["δ^{-1} 约束 (需匹配 RHS=Σ k_α(4) s_{α,1}): LHS = Res[R,4]^T p_0 + R_0^T p_{-1},"];
Print["   ||LHS|| = ", Norm[N[T4 . p0v + Transpose[R04] . p2v]],
      "  (非零 ⟹ 伙伴在 4 的简单残量承接, 或 k_α(4)=0)"];
Print["同样 (corner, sp=6): δ^{-2} 约束 Res[R,6]^T r_2 == 0 已验证 True;",
      " δ^{-1} 约束 R_0^T r_2 非零 (范数 29.2) ⟹ 二阶伙伴在 6 (= 双提升目标)"];

Print["\n================================================================"];
Print["[7] 若 lowering 矩阵已算好: det L 零点处零空间"];
Print["================================================================"];
If[FileExistsQ["tb123_lowering.mx"],
  Get["tb123_lowering.mx"];
  CMl = CMl /. normD;
  Print["L dims = ", Dimensions[CMl]];
  detLnum = Together[Det[CMl] /. kinNum];
  Print["det L 因子 = ", Factor[detLnum]];
  (* L 零点 4 处的 leading-order *)
  poL4 = Table[Quiet[Series[CMl[[i, j]] /. kinNum, {d, 4, 1}]], {i, 22}, {j, 22}];
  maxord = Max[Table[If[Head[poL4[[i, j]]] === SeriesData, -poL4[[i, j, 4]], 0], {i, 22}, {j, 22}]];
  L4 = If[maxord > 0, Quiet[Limit[(d - 4) CMl, d -> 4]] /. kinNum, CMl /. d -> 4 /. kinNum];
  Print["L 在 4 的 leading-order 对象: ", If[maxord > 0, "Res[L,4]", "L(4)"],
        "  nullity(L^T) = ", Length[NullSpace[Transpose[L4]]]],
  Print["(tb123_lowering.mx 尚未生成, 见 tb123_lowering.log)"]];
Print["\n图谱结束"];
