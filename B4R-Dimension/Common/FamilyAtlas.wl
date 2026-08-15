(* Common/FamilyAtlas.wl — 通用家族图谱检查引擎 (2026-08-15) *)
(*
  汇总 TB123 / Box / SR212m3 / SR212m0 四族图谱的全部检查项, 对任意家族一键运行。
  前置: 已 Get 族 Common.wl (提供 FIDev 加载; 本模块自带 normD, 不依赖族模块)。

  数据约定 (均在运行目录):
    raising mx : {CM, masters, effM, drR}     (DimensionalRecurrence Direction->"Raising")
    lowering mx: {LM, masters, effL, drL}     (可选; Direction->"Lowering")
    rules mx   : {rulesA, masters, targets}   (BladeReduce; rulesA 为规则列表)
    rank mx    : {rankRules, mastersR, rankTargets} (可选; 负指标目标)

  用法:
    cfg = <| "Family"     -> "SR212m0",
             "RaisingMX"  -> "sr212m0_drr_raising.mx",
             "LoweringMX" -> "sr212m0_drr_lowering.mx",
             "RulesMX"    -> "sr212m0_rules.mx",
             "RankMX"     -> "sr212m0_rankrules.mx" |>;   (* 后三项可选 *)
    RunFamilyAtlas[cfg];

  检查项 (对应 RunFamilyAtlas 各节):
    [1] masters 对齐 (DRR 基 vs 规则基)
    [2] det R / det L 因子化 + 闭合 det L(d)*det R(d+2) = 1
    [3] det R 零点谱: nullity / 秩 / 零本征值数, 饱和检验 (阶数 vs nullity)
    [4] R 元素极点扫描 (S = det 零点 U 元素极点)
    [5] 各 S 点 R_k Laurent 分解: leading-order 矩阵与秩
    [6] 约化系数 d-极点 (dot 目标): 极点+阶数, degD, 塔结构
    [7] rank 目标 d-极点 (若有 rank 规则)
    [8] 吸收/传播检验: 每个实际极点 d0, 残量 vs sp=d0+2 处 leading-order
        矩阵零空间 (R^T r = 0 张成检验), span vs nullity (占满分析)
    [8b] det 零点处 R_k / L_k 左零空间序列: 零点阶数内的全部 R_k/L_k
        (首非零阶起), 逐阶 ker(R_k^T)/ker(L_k^T)
    [8c] Laurent 主部 {r_m} 对齐: c = sum r_m/(d-d_a)^m 的每个 r_m
        与 sp=d_a+2 处 ker(R_k^T) (向上/dot 塔) 及 sm=d_a-2 处
        ker(L_k^T) (向下/rank 塔) 的逐阶成员关系
    [9] kappa=1/d 分析: R(1/kappa) 各阶矩阵零空间 vs 系数多项式增长 (degD)
   [10] 留数方向: 各 d0 代表留数向量, 两两夹角, 与坐标基对照
   [11] L 在传播点的结构: L0 = L(sp) 秩与零空间
   [12] 块/对角结构: sector 解耦检测
*)

FAnormD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};

(* ---- 工具 ---- *)

(* 首非零 Laurent 阶: Exponent 对 SeriesData 给截断阶, 不可用; 扫描 SeriesCoefficient *)
FALeadOrd[f_, var_, pt_, kmin_: -6, kmax_: 2] := Module[{s, k},
  If[f === 0, Return[Infinity]];
  s = Series[f, {var, pt, kmax}];
  k = kmin;
  While[SeriesCoefficient[s, k] === 0 && k < kmax, k++];
  k];

(* 首非零阶的系数矩阵 (leading-order 矩阵; 元素阶不同者补 0) *)
FALeadMat[M_, var_, pt_] := Module[{el, mo, n},
  n = Length[M];
  el = Table[FALeadOrd[M[[i, j]], var, pt], {i, n}, {j, n}];
  mo = Min[el];
  {mo, Table[If[el[[i, j]] === mo,
    SeriesCoefficient[Series[M[[i, j]], {var, pt, mo + 2}], mo], 0],
    {i, n}, {j, n}] // Factor}];

(* 有理系数的 d-极点表: {{极点, 阶}, ...} *)
FAPoleTab[c_, dsym_] := Module[{fl, out = {}, fac, rt},
  fl = FactorList[Denominator[Together[c]]];
  Do[fac = fl[[i, 1]];
    If[! FreeQ[fac, dsym],
      rt = dsym /. Quiet[Solve[fac == 0, dsym]];
      Do[If[NumericQ[r], AppendTo[out, {r, fl[[i, 2]]}]], {r, rt}]],
    {i, Length[fl]}];
  out];

(* 合并为 Association[极点 -> 最高阶] *)
FAMergePoles[ps_] := Association[Rule @@@ Sort[
  {#[[1, 1]], Max[#[[All, 2]]]} & /@ GatherBy[ps, First]]];

(* 多项式的 d-零点 (含重数): FactorList 的指数即重数 *)
FAPolyZeros[poly_, dsym_] := Module[{fl, out = {}, fac, rt},
  fl = FactorList[poly];
  Do[fac = fl[[i, 1]];
    If[! FreeQ[fac, dsym],
      rt = dsym /. Quiet[Solve[fac == 0, dsym]];
      Do[If[NumericQ[r], AppendTo[out, {r, fl[[i, 2]]}]], {r, rt}]],
    {i, Length[fl]}];
  FAMergePoles[out]];

FADegOf[c_, dsym_] := Exponent[Numerator[Together[c]], dsym] -
  Exponent[Denominator[Together[c]], dsym];

(* ---- 数据装载 ---- *)

FALoad[cfg_Association] := (
  FAfam = cfg["Family"];
  Get[cfg["RaisingMX"]];
  FACM = CM /. FAnormD;
  FAMastersDRR = masters;
  FAn = Length[FACM];
  FALM = If[KeyExistsQ[cfg, "LoweringMX"] && FileExistsQ[cfg["LoweringMX"]],
    Get[cfg["LoweringMX"]]; LM /. FAnormD, None];
  Get[cfg["RulesMX"]];
  FARules = Association[rulesA];
  FAMasters = masters;
  FATargets = Keys[FARules];
  FARank = If[KeyExistsQ[cfg, "RankMX"] && FileExistsQ[cfg["RankMX"]],
    Get[cfg["RankMX"]]; <|"rules" -> Association[rankRules],
      "masters" -> mastersR, "targets" -> rankTargets|>, None];
  Print["masters(DRR) 与 masters(rules) 指标对齐: ",
    (Rest /@ (List @@ # & /@ FAMastersDRR)) === (Rest /@ (List @@ # & /@ FAMasters))];
);

FAcv[k_] := Table[Coefficient[FARules[k], m] /. FAnormD, {m, FAMasters}];
FArankcv[k_] := Table[Coefficient[FARank["rules"][k], m] /. FAnormD,
  {m, FARank["masters"]}];

(* ---- [2] det 因子化 + 闭合 ---- *)

FASectionDet[] := (
  Print["\n================================================================"];
  Print["[2] det R / det L 因子化 + 闭合"];
  Print["================================================================"];
  FAdetR = Factor[Together[Det[FACM]]];
  Print["det R = ", FAdetR];
  FAzeros = FAPolyZeros[Numerator[Together[Det[FACM]]], d];
  Print["det R 零点 {d* -> 阶}: ", FAzeros];
  If[FALM =!= None,
    FAdetL = Factor[Together[Det[FALM]]];
    Print["det L = ", FAdetL];
    Print["闭合 det L(d)*det R(d+2) - 1 == 0 ? ",
      Simplify[Together[Det[FALM] (Det[FACM] /. d -> d + 2) - 1]] == 0],
    Print["(无 lowering 数据)"]];
);

(* ---- [3] 零点谱 ---- *)

FASectionSpectrum[] := (
  Print["\n================================================================"];
  Print["[3] det R 零点谱: 阶数 vs nullity vs 零本征值数"];
  Print["================================================================"];
  Do[d0 = z;
    M0 = FACM /. d -> d0;
    nl = Length[NullSpace[Transpose[M0]]];
    rk = MatrixRank[M0];
    ze = Length[Select[Eigenvalues[M0], # === 0 &]];
    Print["d*=", d0, ": det 阶=", FAzeros[d0], "  nullity(R^T)=", nl,
      "  秩=", rk, "  零本征值数=", ze,
      "  [饱和 nullity=阶? ", nl === FAzeros[d0], "]"],
    {z, Keys[FAzeros]}];
);

(* ---- [4] 元素极点扫描 ---- *)

FASectionElementPoles[] := (
  Print["\n================================================================"];
  Print["[4] R 元素极点扫描"];
  Print["================================================================"];
  FAelPoles = FAMergePoles[Flatten[FAPoleTab[#, d] & /@
    DeleteCases[Flatten[FACM], 0], 1]];
  Print["R 元素极点 {d* -> 最深阶}: ", FAelPoles];
  FAS = Sort[DeleteDuplicates[Keys[FAzeros] ~Join~ Keys[FAelPoles]]];
  Print["S = det 零点 U 元素极点: ", FAS];
);

(* ---- [5] R_k 分解 ---- *)

FASectionRk[] := (
  Print["\n================================================================"];
  Print["[5] 各 S 点 R_k 分解 (leading-order 矩阵)"];
  Print["================================================================"];
  Do[sp0 = FAS[[i]];
    mo2 = FALeadMat[FACM, d, sp0];
    Print["sp=", sp0, ": leading 阶=", mo2[[1]],
      "  秩=", MatrixRank[mo2[[2]]],
      "  nullity(R^T)=", Length[NullSpace[Transpose[mo2[[2]]]]],
      "  leading 矩阵=", mo2[[2]]],
    {i, Length[FAS]}];
);

(* ---- [6] dot 系数极点 ---- *)

FASectionCoeffPoles[] := (
  Print["\n================================================================"];
  Print["[6] 约化系数 d-极点 (rules 目标)"];
  Print["================================================================"];
  FAcvs = Association[Table[k -> FAcv[k], {k, FATargets}]];
  FAPoles = Association[Table[
    k -> FAMergePoles[Flatten[FAPoleTab[#, d] & /@ FAcvs[k], 1]],
    {k, FATargets}]];
  FADeg = Association[Table[k -> Max[FADegOf[#, d] & /@ FAcvs[k]],
    {k, FATargets}]];
  FAallPoles = Sort[DeleteDuplicates[Flatten[Keys /@ Values[FAPoles]]]];
  Print["全部 d-极点并集: ", FAallPoles];
  Print["degD 范围: ", Min[Values[FADeg]], "..", Max[Values[FADeg]]];
);

(* ---- [7] rank 系数极点 ---- *)

FASectionRank[] := (
  Print["\n================================================================"];
  Print["[7] rank 目标 d-极点"];
  Print["================================================================"];
  If[FARank =!= None,
    FARankPoles = Association[Table[
      k -> FAMergePoles[Flatten[FAPoleTab[#, d] & /@ FArankcv[k], 1]],
      {k, FARank["targets"]}]];
    Do[k = FARank["targets"][[i]];
      Print["  ", Rest[List @@ k], "  极点: ", FARankPoles[k],
        "  degD: ", Max[FADegOf[#, d] & /@ FArankcv[k]]],
      {i, Length[FARank["targets"]]}],
    Print["(无 rank 数据, 跳过)"]];
);

(* ---- [8] 吸收/传播检验 ---- *)

FAAbsorb[cvsAssoc_, polesAssoc_, targets0_, tag_] := (
  allP = Sort[DeleteDuplicates[Flatten[Keys /@ Values[polesAssoc]]]];
  Do[d0 = allP[[i]];
    sp = d0 + 2;
    lm = FALeadMat[FACM, d, sp];
    M0 = lm[[2]];
    ker = NullSpace[Transpose[M0]];
    ks0 = Select[targets0, KeyExistsQ[polesAssoc[#], d0] &];
    res = Table[
      mm = polesAssoc[k][d0];
      Limit[(d - d0)^mm cvsAssoc[k], d -> d0],
      {k, ks0}];
    absorb = Table[Together[Transpose[M0] . r] === ConstantArray[0, FAn],
      {r, res}];
    span = If[Length[res] > 0, MatrixRank[res], 0];
    Print[tag, " d0=", d0, "  sp=", sp, "  leading 阶=", lm[[1]],
      "  nullity=", Length[ker], "  极点目标数=", Length[ks0],
      "  残量span=", span, "  吸收: ", Tally[absorb]],
    {i, Length[allP]}];
);

FASectionAbsorb[] := (
  Print["\n================================================================"];
  Print["[8] 吸收/传播检验 (张成判据 R^T r = 0)"];
  Print["================================================================"];
  FAAbsorb[FAcvs, FAPoles, FATargets, "[rules]"];
  If[FARank =!= None,
    rcvs = Association[Table[k -> FArankcv[k], {k, FARank["targets"]}]];
    FAAbsorb[rcvs, FARankPoles, FARank["targets"], "[rank]"]];
);

(* ---- [8b] 零点处 R_k / L_k 左零空间序列 ---- *)

(* 第 k 阶 Laurent 系数矩阵 (零元素防护) *)
FACoeffMat[M_, var_, pt_, k_] := Table[
  If[M[[i, j]] === 0, 0,
    SeriesCoefficient[Series[M[[i, j]], {var, pt, k + 1}], k]],
  {i, Length[M]}, {j, Length[M]}];

FAKernelReport[M_, var_, pt_, ord_, name_] := Module[{kmin, Rk, nl},
  kmin = FALeadMat[M, var, pt][[1]];
  kmin = Max[kmin, 0];
  Print[name, " 零点 d*=", pt, " (零点阶 ", ord, ", ", name,
    " 首非零阶 ", kmin, "):"];
  Do[Rk = FACoeffMat[M, var, pt, k];
    nl = NullSpace[Transpose[Rk]];
    Print["  ", name, "_", k, ": 秩 ", MatrixRank[Rk],
      "  nullity(", name, "_k^T) ", Length[nl], "  ker: ", nl // Factor],
    {k, kmin, Max[kmin, ord]}]];

FASectionRkLk[] := (
  Print["\n================================================================"];
  Print["[8b] det 零点处 R_k / L_k 左零空间序列"];
  Print["================================================================"];
  Do[FAKernelReport[FACM, d, z, FAzeros[z], "R"], {z, Keys[FAzeros]}];
  If[FALM =!= None,
    FALzeros = FAPolyZeros[Numerator[Together[Det[FALM]]], d];
    Print["det L 零点: ", FALzeros];
    Do[FAKernelReport[FALM, d, z, FALzeros[z], "L"], {z, Keys[FALzeros]}],
    Print["(无 lowering 数据, 跳过 L 部分)"]];
);

(* ---- [8c] Laurent 主部 {r_m} 与 ker(R_k^T) / ker(L_k^T) 对齐 ---- *)

(* 单目标单极点的主部向量序列 {r_mmax, ..., r_1} *)
FAPrincipal[cv_, d0_, mmax_] := Table[
  Table[If[cv[[i]] === 0, 0,
    SeriesCoefficient[Series[cv[[i]], {d, d0, 0}], -m]], {i, FAn}],
  {m, mmax, 1, -1}];

(* 成员性: v ∈ ker(M^T) ? *)
FAInKer[v_, M_] := Together[Transpose[M] . v] === ConstantArray[0, FAn];

FAPrincipalReport[cvsAssoc_, polesAssoc_, targets0_, tag_] := (
  allP = Sort[DeleteDuplicates[Flatten[Keys /@ Values[polesAssoc]]]];
  Do[d0 = allP[[i]];
    sp = d0 + 2;
    sm = d0 - 2;
    (* R 侧 (向上塔, 通常 dot): sp 处 R_k 序列 *)
    kminR = Max[FALeadMat[FACM, d, sp][[1]], 0];
    Rks = Association[Table[k -> FACoeffMat[FACM, d, sp, k], {k, kminR, kminR + 2}]];
    (* L 侧 (向下塔, 通常 rank): sm 处 L_k 序列 *)
    Lks = If[FALM =!= None,
      kminL = Max[FALeadMat[FALM, d, sm][[1]], 0];
      Association[Table[k -> FACoeffMat[FALM, d, sm, k], {k, kminL, kminL + 2}]],
      None];
    ks0 = Select[targets0, KeyExistsQ[polesAssoc[#], d0] &];
    Print[tag, " d0=", d0, " (sp=", sp, ", sm=", sm, ")  极点目标数=",
      Length[ks0]];
    Do[rr = FAPrincipal[cvsAssoc[k0], d0, polesAssoc[k0][d0]];
      Do[r = rr[[jj]];
        m = polesAssoc[k0][d0] - jj + 1;
        inR = Table[FAInKer[r, Rks[k]], {k, Keys[Rks]}];
        inL = If[Lks =!= None, Table[FAInKer[r, Lks[k]], {k, Keys[Lks]}], "-"];
        Print["    ", Rest[List @@ k0], "  r_", m, ": ",
          r // Factor, "  ∈ker R_", Keys[Rks], "^T: ", inR,
          "  ∈ker L_", If[Lks =!= None, Keys[Lks], "-"], "^T: ", inL],
        {jj, Length[rr]}],
      {k0, ks0[[1 ;; Min[3, Length[ks0]]]]}],
    {i, Length[allP]}];
);

FASectionPrincipal[] := (
  Print["\n================================================================"];
  Print["[8c] Laurent 主部 {r_m} 与 ker(R_k^T) / ker(L_k^T) 对齐"];
  Print["================================================================"];
  FAPrincipalReport[FAcvs, FAPoles, FATargets, "[rules]"];
  If[FARank =!= None,
    rcvs2 = Association[Table[k -> FArankcv[k], {k, FARank["targets"]}]];
    FAPrincipalReport[rcvs2, FARankPoles, FARank["targets"], "[rank]"]];
);

(* ---- [9] kappa 分析 ---- *)

FASectionKappa[] := (
  Print["\n================================================================"];
  Print["[9] kappa=1/d: R(1/kappa) 零空间 vs 系数多项式增长"];
  Print["================================================================"];
  Rk = FACM /. d -> 1/kappa;
  el = Table[FALeadOrd[Rk[[i, j]], kappa, 0], {i, FAn}, {j, FAn}];
  mo = Min[el];
  Print["R(1/kappa) 元素阶: ", el, "  最低阶: ", mo];
  Rlead = Table[If[el[[i, j]] === mo,
    SeriesCoefficient[Series[Rk[[i, j]], {kappa, 0, mo + 2}], mo], 0],
    {i, FAn}, {j, FAn}] // Factor;
  Print["leading 矩阵 R_{", mo, "}: ", Rlead,
    "  秩: ", MatrixRank[Rlead],
    "  nullity: ", Length[NullSpace[Transpose[Rlead]]]];
  maxDeg = Max[Values[FADeg]];
  topVecs = Table[
    dg = FADeg[k];
    Table[Coefficient[FAcvs[k][[i]], d, dg], {i, FAn}],
    {k, Select[FATargets, FADeg[#] == maxDeg &]}];
  inKer = Table[Together[Transpose[Rlead] . v] === ConstantArray[0, FAn],
    {v, topVecs}];
  Print["最大 degD = ", maxDeg, "  首项向量数: ", Length[topVecs],
    "  ∈ ker Rlead^T: ", Tally[inKer]];
);

(* ---- [10] 留数方向 ---- *)

FASectionDirections[] := (
  Print["\n================================================================"];
  Print["[10] 留数方向 (各 d0 代表) 与两两夹角"];
  Print["================================================================"];
  cos2[v_, w_] := Together[(v . w)^2/((v . v) (w . w))];
  reps = {};
  Do[ks0 = Select[FATargets, KeyExistsQ[FAPoles[#], d0] &];
    If[Length[ks0] > 0,
      k0 = First[ks0];
      v0 = Limit[(d - d0)^FAPoles[k0][d0] FAcvs[k0], d -> d0];
      AppendTo[reps, d0 -> v0]],
    {d0, FAallPoles}];
  Do[Print["d0=", reps[[i, 1]], "  方向: ", reps[[i, 2]] // Factor],
    {i, Length[reps]}];
  Do[Print["  ", reps[[i, 1]], " vs ", reps[[j, 1]],
      "  |cos|^2 = ", cos2[reps[[i, 2]], reps[[j, 2]]] // Factor],
    {i, Length[reps]}, {j, i + 1, Length[reps]}];
  Do[e = UnitVector[FAn, b];
    Print["  d0=", reps[[i, 1]], "  |cos(e", b, ")|^2 = ",
      cos2[reps[[i, 2]], e] // Factor],
    {i, Length[reps]}, {b, FAn}];
);

(* ---- [11] L 在传播点 ---- *)

FASectionLowering[] := (
  Print["\n================================================================"];
  Print["[11] L 在各 sp = d0+2 的 L0 结构"];
  Print["================================================================"];
  If[FALM =!= None,
    Do[d0 = FAallPoles[[i]];
      sp = d0 + 2;
      lm = FALeadMat[FALM, d, sp];
      Print["sp=", sp, ": L leading 阶=", lm[[1]],
        "  秩=", MatrixRank[lm[[2]]],
        "  nullity(L^T)=", Length[NullSpace[Transpose[lm[[2]]]]]],
      {i, Length[FAallPoles]}],
    Print["(无 lowering 数据, 跳过)"]];
);

(* ---- [12] 解耦检测 ---- *)

FASectionDecoupling[] := (
  Print["\n================================================================"];
  Print["[12] 块/对角结构 (sector 解耦)"];
  Print["================================================================"];
  offdiag = Flatten[Table[If[i =!= j, FACM[[i, j]], 0], {i, FAn}, {j, FAn}]];
  Print["R 全部非对角元为零 (完全解耦)? ",
    AllTrue[DeleteCases[offdiag, 0], # === 0 &] || Length[DeleteCases[offdiag, 0]] === 0];
  nz = Select[Flatten[Table[{i, j, FACM[[i, j]]}, {i, FAn}, {j, FAn}], 1],
    #[[1]] =!= #[[2]] && #[[3]] =!= 0 &];
  If[Length[nz] > 0,
    Print["非零非对角元 (耦合对): ", nz[[All, 1 ;; 2]]],
    Print["无耦合对: DRR 为 ", FAn, " 条独立 1x1 递推"]];
);

(* ---- 总驱动 ---- *)

RunFamilyAtlas[cfg_Association] := (
  Print["################ FamilyAtlas: ", cfg["Family"], " ################"];
  FALoad[cfg];
  FASectionDet[];
  FASectionSpectrum[];
  FASectionElementPoles[];
  FASectionRk[];
  FASectionCoeffPoles[];
  FASectionRank[];
  FASectionAbsorb[];
  FASectionRkLk[];
  FASectionPrincipal[];
  FASectionKappa[];
  FASectionDirections[];
  FASectionLowering[];
  FASectionDecoupling[];
  Print["\n################ FamilyAtlas 结束 ################"];
);
