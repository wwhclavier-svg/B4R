(* sr212m0_atlas.wl — 无质量 SR212 (2L1P sunrise, 全无质量) 家族完整图谱 *)
(* 类比 Box.md / TB123.md Part III / SR212m3.md 的结构 *)
(* 数据: sr212m0_drr_raising.mx ({CM, masters, effM, drR}) + 同 lowering *)
(* 运动学: s = 3/2 (kin1); 第二点 s = 1 (kin2, 运动学无关性) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["Common.wl"];   (* numRoots 等族级工具; fam/SetTopology 由本脚本下文覆盖 *)

normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kin1 = {s -> 3/2};
kin2 = {s -> 1};

SetTopology["SR212m0", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, (l1 + l2 + p)^2},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1}
]];
fam = "SR212m0";

Get["sr212m0_drr_raising.mx"];   (* {CM, masters, effM, drR} *)
If[FileExistsQ["sr212m0_drr_lowering.mx"],
  Get["sr212m0_drr_lowering.mx"]; LMd0 = LM /. normD,
  LMd0 = None];
CMd = CM /. normD;
n = Length[masters];
effN = Length[effM];
Print["masters: ", Rest /@ (List @@ # & /@ masters)];
Print["CM dims: ", Dimensions[CM], "  effM: ", effN];

Print["================================================================"];
Print["[1] det R 与 det L 完整因子化"];
Print["================================================================"];
detR = Together[Det[CMd]];
Print["det R = ", detR];
facR = Factor[detR];
Print["因子化: ", facR];
Print["det R 是多项式? ", PolynomialQ[detR, d], "  R 元素仿射 (R''==0)? ",
  Simplify[D[CMd, d, d] == ConstantArray[0, {n, n}]]];
If[LMd0 =!= None,
  detL = Together[Det[LMd0]];
  Print["det L = ", detL];
  Print["闭合 det L(d)*det R(d+2) - 1 == 0 ? ",
    Simplify[Together[detL (detR /. d -> d + 2) - 1]] == 0],
  Print["(无 lowering 数据)"]];
r0 = Module[{num = Numerator[facR], mult},
  mult[z_] := Module[{q = num, k = 0},
    While[PolynomialRemainder[q, d - z, d] === 0,
      q = PolynomialQuotient[q, d - z, d]; k++]; k];
  {#, mult[#]} & /@ numRoots[num, d]];
Print["det R 零点 {d*, 阶}: ", r0];

Print["\n================================================================"];
Print["[2] det R 零点: 阶数 + nullity + 本征值零点阶 (谱结构)"];
Print["================================================================"];
zerosR = r0;
Do[d0 = zr[[1]];
  ord = zr[[2]];
  M0 = CMd /. d -> d0;
  nl = Length[NullSpace[Transpose[M0]]];
  rk = MatrixRank[M0];
  ev = Eigenvalues[M0];
  zev = Select[ev, # === 0 &];
  Print["d*=", d0, ": det 阶=", ord, "  nullity(R^T)=", nl, "  秩=", rk,
    "  零本征值数=", Length[zev], "  [SAT? ", nl === ord, "]"],
  {zr, zerosR}];

Print["\n================================================================"];
Print["[3] R_k 分解: 零点处 Laurent 系数矩阵的秩/nullity"];
Print["================================================================"];
Do[d0 = zr[[1]];
  ord = zr[[2]];
  Do[k = kk;
    Rk = If[k == 0, CMd /. d -> d0,
      (D[CMd, {d, k}] /. d -> d0)/k!];
    rk = MatrixRank[Rk];
    Print["  d*=", d0, " R_", k, ": 秩=", rk, "  nullity=", Length[NullSpace[Transpose[Rk]]]],
    {kk, 0, 2}],
  {zr, zerosR}];

Print["\n================================================================"];
Print["[4] 零空间结构: 右核/左核"];
Print["================================================================"];
Do[d0 = zr[[1]];
  M0 = CMd /. d -> d0;
  rk = NullSpace[M0];
  lk = NullSpace[Transpose[M0]];
  Print["d*=", d0, ": 右核维=", Length[rk], "  左核维=", Length[lk],
    "  右核示例: ", If[Length[rk] > 0, N[rk[[1]], 4], "-"]],
  {zr, zerosR}];

Print["\n================================================================"];
Print["[5] 约化系数 d-极点 (目标 = corner + dot 提升, 需 sr212m0_rules.mx)"];
Print["================================================================"];
If[FileExistsQ["sr212m0_rules.mx"],
  Get["sr212m0_rules.mx"];
  coeffVec[t_] := Table[Coefficient[rulesA[t], m] /. normD, {m, masters}];
  targetsA = Keys[rulesA];
  poleSet = {};
  Do[t = tg;
    cv = coeffVec[t];
    Do[i = mi;
      If[cv[[i]] =!= 0,
        fl = FactorList[Denominator[Together[cv[[i]]]]];
        Do[fac = fl[[j, 1]];
          If[!FreeQ[fac, d] && PolynomialQ[fac, d],
            sol = Quiet[Solve[fac == 0, d]];
            Do[If[NumericQ[d /. sol[[k]]], AppendTo[poleSet, d /. sol[[k]]]], {k, Length[sol]}]],
          {j, Length[fl]}]],
      {mi, n}],
    {tg, targetsA}];
  Print["全部目标系数 d-极点并集: ", Sort[DeleteDuplicates[poleSet]]];
  Print["目标数: ", Length[targetsA], "  全部系数为 d-多项式? ",
    Length[poleSet] === 0],
  Print["(无规则数据, 跳过)"]];

Print["\n================================================================"];
Print["[6] 运动学无关性: kin2 (s=1) 的 det R 结构"];
Print["================================================================"];
If[FileExistsQ["sr212m0_drr_raising_kin2.mx"],
  Get["sr212m0_drr_raising_kin2.mx"];
  CM2 = CM2 /. normD;
  detR2 = Together[Det[CM2]];
  Print["det R (kin2) = ", Factor[detR2]];
  Print["d-结构与 kin1 逐因子一致? ",
    Factor[detR2]/(detR /. d -> d) === 1 || Simplify[Factor[detR2] == facR]],
  Print["(无 kin2 数据, 跳过)"]];

Print["\n================================================================"];
Print["[7] 无穷远点 d->Infinity: kappa = 1/d 结构 (若 R 仿射)"];
Print["================================================================"];
If[Simplify[D[CMd, d, d] == ConstantArray[0, {n, n}]],
  B1 = D[CMd, d];
  A1 = CMd /. d -> 0;
  Print["B = R' 特征多项式: ", Factor[CharacteristicPolynomial[B1, x]]];
  Print["B 可逆? ", Det[B1] =!= 0, "  det B = ", Det[B1]];
  Print["det M(kappa) = det(B + kappa A) = ", Factor[Det[B1 + kappa A1]]],
  Print["(R 非仿射, 跳过 κ 分析)"]];

Print["\n图谱结束"];
