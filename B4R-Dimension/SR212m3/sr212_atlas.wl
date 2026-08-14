(* sr212_atlas.wl — SR212m3 家族完整图谱 (镜像 tb123_atlas.wl) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
normD = {x_Symbol /; SymbolName[x] === "d" :> d};

Get["sr212m3_drr8_v2.mx"];     (* {CM, masters, effR, drR} *)
Get["sr212m3_lowering_v2.mx"]; (* {LM, masters, effL, drL} *)
Print["CM dims: ", Dimensions[CM], "  LM dims: ", Dimensions[LM]];
CMd = CM /. normD;
LMd = LM /. normD;

Print["================================================================"];
Print["[1] det R8 完整因子化 (kin {msq=1, s=3/2})"];
Print["================================================================"];
detRnum = Together[Det[CMd] /. kinH];
Print["det R = ", Factor[detRnum]];

Print["\n================================================================"];
Print["[2] det R 零点/极点阶数 (Series) 与零空间维数"];
Print["================================================================"];
poleOrd[poly_, d0_] := Module[{sd}, sd = Quiet[Series[poly, {d, d0, 4}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];
numFac = FactorList[Numerator[detRnum]];
zeros = Sort[Flatten[Table[If[FreeQ[numFac[[i, 1]], d], Nothing,
  Quiet[d /. Solve[numFac[[i, 1]] == 0, d]], {i, Length[numFac]}]]]];
Print["det R 零点: ", DeleteDuplicates[zeros]];
Do[d0 = DeleteDuplicates[zeros][[k]];
  Print["  d=", d0, ": 阶 = ", poleOrd[detRnum, d0]],
  {k, Length[DeleteDuplicates[zeros]]}];
denFac = FactorList[Denominator[detRnum]];
denZeros = Flatten[Table[If[FreeQ[denFac[[i, 1]], d], Nothing,
  Quiet[d /. Solve[denFac[[i, 1]] == 0, d]], {i, Length[denFac]}]]];
If[Length[denZeros] > 0, Do[d0 = DeleteDuplicates[denZeros][[k]];
  Print["  det R 极点 d=", d0, ": 阶 = ", poleOrd[detRnum, d0]],
  {k, Length[DeleteDuplicates[denZeros]]}]];
(* 零空间 *)
Do[d0 = DeleteDuplicates[zeros][[k]];
  M0 = CMd /. d -> d0;
  M0k = N[M0 /. kinH, 40];
  If[!FreeQ[M0k, Indeterminate | DirectedInfinity],
    M0k = N[Quiet[Limit[(d - d0) CMd, d -> d0]] /. kinH, 40]];
  Print["  d*=", d0, ": nullity(R^T) = ", Length[NullSpace[Transpose[M0k]]],
    "  秩 = ", MatrixRank[M0k]],
  {k, Length[DeleteDuplicates[zeros]]}];

Print["\n================================================================"];
Print["[3] det L8 (lowering 矩阵实测) 结构"];
Print["================================================================"];
detLnum = Together[Det[LMd] /. kinH];
Print["det L = ", Factor[detLnum]];
Lfac = FactorList[Numerator[detLnum]];
Lzeros = Sort[DeleteDuplicates[Flatten[Table[If[FreeQ[Lfac[[i, 1]], d], Nothing,
  Quiet[d /. Solve[Lfac[[i, 1]] == 0, d]], {i, Length[Lfac]}]]]]];
Print["det L 零点: ", Lzeros];
Do[d0 = Lzeros[[k]]; Print["  d=", d0, ": 阶 = ", poleOrd[detLnum, d0]],
  {k, Length[Lzeros]}];
Lden = FactorList[Denominator[detLnum]];
Lpoles = Sort[DeleteDuplicates[Flatten[Table[If[FreeQ[Lden[[i, 1]], d], Nothing,
  Quiet[d /. Solve[Lden[[i, 1]] == 0, d]], {i, Length[Lden]}]]]]];
Print["det L 极点: ", Lpoles];
Do[d0 = Lpoles[[k]]; Print["  d=", d0, ": 阶 = ", poleOrd[detLnum, d0]],
  {k, Length[Lpoles]}];
(* L 零点处零空间 *)
If[Length[Lzeros] > 0,
  d0 = Lzeros[[1]];
  poL = Table[Quiet[Series[LMd[[i, j]] /. kinH, {d, d0, 1}]], {i, 8}, {j, 8}];
  maxord = Max[Table[If[Head[poL[[i, j]]] === SeriesData, -poL[[i, j, 4]], 0], {i, 8}, {j, 8}]];
  L4 = If[maxord > 0, N[Quiet[Limit[(d - d0) LMd, d -> d0]] /. kinH, 40],
      N[LMd /. d -> d0 /. kinH, 40]];
  Print["L 在 d=", d0, " 的 leading-order: ", If[maxord > 0, "Res[L,d*]", "L(d*)"],
        "  nullity(L^T) = ", Length[NullSpace[Transpose[L4]]]]];

Print["\n================================================================"];
Print["[4] det R 零点处本征值零点阶数 (比值法)"];
Print["================================================================"];
eigOrd2[d0_, e1_, e2_] := Module[{M1, M2, ev1, ev2, k},
  M1 = N[CMd /. d -> (d0 + e1) /. kinH, 60];
  M2 = N[CMd /. d -> (d0 + e2) /. kinH, 60];
  ev1 = Sort[Eigenvalues[M1], Abs[#1] < Abs[#2] &];
  ev2 = Sort[Eigenvalues[M2], Abs[#1] < Abs[#2] &];
  k = Table[If[Abs[ev2[[i]]] > 10^-40 && Abs[ev1[[i]]] > 10^-40,
    Log[Abs[ev1[[i]]]/Abs[ev2[[i]]]]/Log[e1/e2], 0], {i, 8}];
  k];
Do[d0 = DeleteDuplicates[zeros][[k]];
  kk = eigOrd2[d0, 10^-3, 10^-6];
  nz = Count[kk, _?(# > 0.5 &)];
  ords = Sort[Round[Select[kk, # > 0.5 &]]];
  Print["  d*=", d0, ": 零本征值数 = ", nz, "  零点阶 = ", ords, "  阶数和 = ",
        Total[ords], "  (det 阶: ", poleOrd[detRnum, d0], ")",
        If[Total[ords] === poleOrd[detRnum, d0], "  ✓", "  ✗"]],
  {k, Length[DeleteDuplicates[zeros]]}];

Print["\n================================================================"];
Print["[5] 约化系数示例 (Laurent 主部之和)"];
Print["================================================================"];
Get["sr212_3m_highrank.mx"];   (* {rulesA, masters, targets, effM} *)
rulesA2 = rulesA;
c8[nu_List] := Module[{tgt = j[fam, Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[8, pos]]];
  expr = rulesA2[tgt];
  Table[Coefficient[expr, masters[[i]]], {i, 8}]];
showT[nu_, ncomp_] := Module[{c8v, comps},
  c8v = c8[nu] /. kinH;
  comps = Select[Range[8], c8v[[#]] =!= 0 &];
  Print["目标 ", ToString[nu], ": 非零分量 ", Length[comps]];
  Do[mi = comps[[i]];
    ap = Apart[c8v[[mi]] /. normD, d];
    Print["  c[", ToString[masters[[mi]]], "] = ", ap],
    {i, Min[ncomp, Length[comps]]}]];
showT[{1, 0, 1, -3, 1}, 2];   (* rank3: 极点 {0, 2/3} *)
showT[{1, 0, 1, -6, 1}, 2];   (* rank6: 极点含 -2 *)

Print["\n================================================================"];
Print["[6] 残量空间: 各极点处张成 vs 核维数 + 嵌套"];
Print["================================================================"];
poleTargets = {pt1, pt2, pt3, pt4, pt5, pt6, pt7} = {{1,0,1,-3,1}, {1,-3,1,0,1}, {1,0,1,-4,1},
  {1,-1,1,-3,1}, {1,0,1,-5,1}, {1,-1,1,-4,1}, {1,0,1,-6,1}};
allPoleNus = Union[poleTargets, {{1,-2,1,-4,1}, {1,-4,1,-2,1}, {1,-5,1,-1,1}, {1,-6,1,0,1},
  {1,-1,1,-5,1}, {1,-2,1,-3,1}, {1,-3,1,-2,1}, {1,-4,1,-1,1}, {1,-5,1,0,1}}];
Do[d0 = pols[[1]];
  r1s = Select[Table[c8[nu][[All]] /. kinH, {nu, allPoleNus}], ! AllTrue[#, # === 0 &] &];
  r1s = Select[r1s, (ap2 = Together[#]; den2 = Denominator[ap2];
    If[den2 === 1, False, ! FreeQ[FactorList[den2], _?((#[[1]] /. d -> d0) === 0 && ! FreeQ[#[[1]], d] &)]]) &];
  r1v = Table[Quiet[Residue[r1s[[i]] /. normD, {d, d0}]], {i, Length[r1s]}];
  r1v = Select[r1v, ! AllTrue[#, # === 0 &] &];
  r0v = Table[Quiet[SeriesCoefficient[Series[r1s[[i]] /. normD, {d, d0, 1}], 0]], {i, Length[r1s]}];
  r0v = Select[r0v, ! AllTrue[#, # === 0 &] &];
  Print["极点 d0=", d0, ": 携带者 ", Length[r1v], ", span(r1) = ", MatrixRank[N[r1v]],
    "  span(r0) = ", MatrixRank[N[r0v]],
    "  联合 = ", MatrixRank[Join[N[r1v], N[r0v]]]],
  {pols, {{0}, {2/3}, {-2/3}, {-4/3}, {-2}}}];
Print["图谱结束"];
