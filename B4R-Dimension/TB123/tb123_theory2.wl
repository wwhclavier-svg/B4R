(* tb123_theory2.wl — 残量几何与平衡检验 (数值化) *)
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
residueVec[nu_, d0_] := (Table[Quiet[Residue[coeffVec[nu][[i]] /. normD, {d, d0}]], {i, Length[effR]}] /. kinNum) // N;
leadVec[nu_, d0_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], -2]], {i, Length[effR]}] /. kinNum // N;

Res6 = Quiet[Limit[(d - 6) CMd, d -> 6]] /. kinNum;    (* 22x22 exact *)
Res4 = Quiet[Limit[(d - 4) CMd, d -> 4]] /. kinNum;
R8lim = Quiet[Limit[CMd, d -> 8]] /. kinNum;
R5 = CMd /. d -> 5; R5 = R5 /. kinNum;

Print["=== [A] sp=6 (元素极点): corner@4 的首阶/简单残量吸收检验 ==="];
r2c = leadVec[{1,1,1,1,1,1,0}, 4];
r1c = residueVec[{1,1,1,1,1,1,0}, 4];
Print["corner 在 4 的 (d-4)^-2 系数 r2 支撑: ", Count[r2c, _?(Abs[#] > 10^-9 &)], " 分量"];
Print["corner 在 4 的简单残量 r1 支撑: ", Count[r1c, _?(Abs[#] > 10^-9 &)], " 分量"];
Print["||Res[R,6]^T r2|| = ", Norm[Transpose[Res6] . r2c], "   (0 => 首阶被吸收)"];
Print["||Res[R,6]^T r1|| = ", Norm[Transpose[Res6] . r1c], "   (0 => 简单残量被吸收)"];
Print["ker Res[R,6]^T 维数 = ", Length[NullSpace[Transpose[Res6]]]];
Print["Res[R,6] 秩 = ", MatrixRank[Res6]];

Print["\n=== [B] dot=1 在 6 的残量 -> sp=8 (可去奇点, R(8) 极限可逆) ==="];
q1 = residueVec[{2,1,1,1,1,1,0}, 6];
q1b = residueVec[{1,1,1,1,2,2,0}, 6];
Print["R(8)lim 可逆: ", Det[R8lim] =!= 0, "  |det| = ", Abs[Det[R8lim]] // N];
Print["||R(8)^T q1||  = ", Norm[Transpose[R8lim] . q1]];
Print["||R(8)^T q1b|| = ", Norm[Transpose[R8lim] . q1b]];

Print["\n=== [C] rank 链: rank1@3 -> sp=5 (detR 零点); rank2@2 -> sp=4 (元素极点+det零点) ==="];
p1 = residueVec[{1,1,1,1,1,1,-1}, 3];
p2 = residueVec[{1,1,1,1,1,1,-2}, 2];
Print["||R(5)^T p1||  = ", Norm[Transpose[R5] . p1], "  ker R(5)^T 维 = ", Length[NullSpace[Transpose[R5]]]];
Print["||Res[R,4]^T p2|| = ", Norm[Transpose[Res4] . p2], "  ker Res[R,4]^T 维 = ", Length[NullSpace[Transpose[Res4]]]];
Print["Res[R,4] 秩 = ", MatrixRank[Res4]];

Print["\n=== [D] d0=4 残量几何: 全部落在 Res[R,6]^T 行空间? 秩/方向 ==="];
targets4 = {{1,1,1,1,1,1,0}, {2,1,1,1,1,1,0}, {1,2,1,1,1,1,0}, {1,1,2,1,1,1,0},
            {1,1,1,2,1,1,0}, {1,1,1,1,2,1,0}, {1,1,1,1,1,2,0}, {2,2,1,1,1,1,0},
            {2,1,2,1,1,1,0}, {1,1,1,1,2,2,0}, {1,1,1,1,1,1,-1}, {1,1,1,1,1,1,-2},
            {2,1,1,1,1,1,-1}, {1,1,1,1,1,2,-1}, {2,2,1,1,1,1,-1}};
res4 = Select[Table[residueVec[t, 4], {t, targets4}], ! AllTrue[#, Abs[#] < 10^-9 &] &];
Print["d0=4 非零残量数: ", Length[res4]];
Print["残量矩阵秩 (numeric): ", MatrixRank[res4]];
ker6 = NullSpace[Transpose[Res6]];
inKer = Count[Table[AllTrue[ker6[[j]] . res4[[i]] & /@ Range[Length[ker6]], Abs[#] < 10^-6 &], {i, Length[res4]}], True];
Print["落在 ker Res[R,6]^T 的残量数: ", inKer, "/", Length[res4]];
(* 方向通用性: 残量两两夹角的 cos *)
Print["残量两两 |cos| (前 6 个非零残量):"];
Do[Do[If[i < j && i <= 6 && j <= 6,
    c = Abs[res4[[i]] . res4[[j]] / (Norm[res4[[i]]] Norm[res4[[j]]])];
    If[c > 10^-6, Print["  cos(", i, ",", j, ") = ", c]]],
  {j, i + 1, Length[res4]}], {i, 1, Length[res4]}];

Print["\n=== [E] 4-pole 阶数随目标变化: 首阶残量 r2 支撑 ==="];
Do[nu = targets4[[k]];
  r2 = leadVec[nu, 4];
  ord = If[Max[Abs[r2]] > 10^-9, 2, 1];
  Print[ToString[nu], "  4-极点阶 = ", ord],
  {k, Length[targets4]}];
Print["复核结束"];
