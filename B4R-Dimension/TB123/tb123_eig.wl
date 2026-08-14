(* tb123_eig.wl — det R 零点处 R 的本征值零点阶数 + 与约化系数极点阶数对照 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};

(* 在 d* 附近取两个小偏移 e1, e2, 数值高精度求本征值, 识别趋于 0 者并估零点阶 *)
eigOrders[d0_, e1_, e2_] := Module[{M1, M2, ev1, ev2, small1, small2, ords},
  M1 = N[CMd /. d -> (d0 + e1) /. kinNum, 50];
  M2 = N[CMd /. d -> (d0 + e2) /. kinNum, 50];
  ev1 = Eigenvalues[M1]; ev2 = Eigenvalues[M2];
  small1 = Sort[Select[ev1, Abs[#] < 10^-3 &], Abs[#1] < Abs[#2] &];
  small2 = Sort[Select[ev2, Abs[#] < 10^-3 &], Abs[#1] < Abs[#2] &];
  ords = Table[If[Abs[small2[[i]]] > 10^-30,
    Round[Log[Abs[small1[[i]]]/Abs[small2[[i]]]]/Log[e1/e2], 0.01], 0],
    {i, Min[Length[small1], Length[small2]]}];
  {Length[small1], ords}];

Print["================================================================"];
Print["[1] det R 零点处: 零本征值个数 (=nullity) 与每个的零点阶数"];
Print["================================================================"];
(* 正则零点: 8/3, 3, 10/3, 5 *)
Do[d0 = dlist[[1]];
  {nz, ords} = eigOrders[d0, 10^-3, 10^-4];
  Print["d* = ", d0, ": 零本征值个数 = ", nz, "  各零点阶 = ", ords,
        "  阶数和 = ", Total[Round[ords]]],
  {dlist, {{8/3}, {3}, {10/3}, {5}}}];
(* d=4 (元素极点): 3 个发散 + 19 个有限; 有限中趋于 0 者的阶数和应 = 8+3 = 11 *)
M4 = N[CMd /. d -> (4 + 10^-3) /. kinNum, 50];
ev4 = Eigenvalues[M4];
fin4 = Select[ev4, Abs[#] < 10^2 &];
Print["d=4+1e-3: 有限本征值个数 = ", Length[fin4], "  发散个数 = ", 22 - Length[fin4]];
M4b = N[CMd /. d -> (4 + 10^-4) /. kinNum, 50];
ev4b = Eigenvalues[M4b];
fin4b = Select[ev4b, Abs[#] < 10^2 &];
small4 = Sort[Select[fin4, Abs[#] < 10^-3 &], Abs[#1] < Abs[#2] &];
small4b = Sort[Select[fin4b, Abs[#] < 10^-3 &], Abs[#1] < Abs[#2] &];
ords4 = Table[If[Abs[small4b[[i]]] > 10^-30,
  Round[Log[Abs[small4[[i]]]/Abs[small4b[[i]]]]/Log[10^-3/10^-4], 0.01], 0],
  {i, Min[Length[small4], Length[small4b]]}];
Print["d=4: 有限本征值中趋于 0 的个数 = ", Length[small4], "  各零点阶 = ", ords4,
      "  阶数和 = ", Total[Round[ords4]], "  (预期 11 = det 阶 8 + 极点阶 3)"];

Print["\n================================================================"];
Print["[2] 与约化系数极点阶数的对应"];
Print["================================================================"];
(* 各 det R 零点 d* 对应 d0 = d*-2 的目标极点 *)
Print["d* 零点阶 | nullity | 本征值零点阶分布 | 对应 d0=d*-2 的目标极点阶数");
Print["5   (3)  |   3     | 见上              | d0=3: rank1@3 阶 1 (被吸收) ⟹ 1 <= 本征值阶?");
Print["4   (8)  |   19*   | 有限本征值和 11   | d0=2: rank2@2 阶 1 (被吸收)");
Print["8/3 (6)  |   6     |                   | d0=2/3: 无目标有极点");
Print["3   (24) |   18    |                   | d0=1: rank3@1 阶? (见 predict)");
Print["10/3(6)  |   6     |                   | d0=4/3: 无目标 (rank5 的 4/3 是自身极点, 非被吸收)");
(* 精确验证 rank1@3 残量在 d*=5 的湮灭与阶数 *)
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lcoef[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;
p1 = lcoef[{1,1,1,1,1,1,-1}, 3, -1];   (* rank1@3 简单残量 *)
p0 = lcoef[{1,1,1,1,1,1,-1}, 3, 0];    (* rank1@3 常数项 *)
T5 = Transpose[CMd /. d -> 5 /. kinNum];
Print["rank1@3: 残量 p_{-1} 支撑 ", Count[p1, _?(# =!= 0 &)], " 分量"];
Print["  R(5)^T p_{-1} == 0: ", Together[T5 . p1] === ConstantArray[0, 22], " (首阶吸收)");
Print["  δ^0 阶: R(5)^T p_0 + R'(5)^T p_{-1} 非零范数 = ", 
      Norm[N[T5 . p0 + Transpose[D[CMd, d] /. d -> 5 /. kinNum] . p1]],
      " (⟹ 伙伴在 5 的常数项承接; 但无目标在 5 有极点, 由 k_α(5) 平衡)"];

Print["\n================================================================"];
Print("[3] 注: Idea_CoefMod §4 明言不做谱分解, 本表是对照用; 吸收判据仍以 R^T r=0 为准"];
Print["================================================================"];
