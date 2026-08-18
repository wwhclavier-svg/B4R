(* sr212m0_atlas2.wl — sr212m0 扩展图谱分析 (2026-08-15) *)
(* 修正 atlas [5] 的系数提取 bug (rulesA 是规则列表非 Association);
   回答: (1) dot 目标真实 d-极点; (2) kappa=1/d 零空间-c 极点对齐;
   (3) Laurent 主部子空间 vs leading-order 矩阵零空间; (4) rank 目标 *)
Get["Common.wl"];
fam = "SR212m0";
Get["sr212m0_drr_raising.mx"];
CMd = CM /. normD;
Get["sr212m0_drr_lowering.mx"];
LMd = LM /. normD;
n = Length[masters];
mastersDRR = masters;
Get["sr212m0_rules.mx"];
ruleAssoc = Association[rulesA];
targetsA = Keys[ruleAssoc];
Print["masters(DRR) === masters(rules) 位置对齐: ",
  (Rest /@ (List @@ # & /@ mastersDRR)) === (Rest /@ (List @@ # & /@ masters))];

cvOf[k_] := Table[Coefficient[ruleAssoc[k], m] /. normD, {m, masters}];

poleTab[c_] := Module[{fl, out = {}, fac, rt},
  fl = FactorList[Denominator[Together[c]]];
  Do[fac = fl[[i, 1]];
    If[! FreeQ[fac, d],
      rt = d /. Quiet[Solve[fac == 0, d]];
      Do[If[NumericQ[r], AppendTo[out, {r, fl[[i, 2]]}]], {r, rt}]],
    {i, Length[fl]}];
  out];
degOf[c_] := Exponent[Numerator[Together[c]], d] -
  Exponent[Denominator[Together[c]], d];
mergePoles[ps_] := Association[Rule @@@ Sort[
  {#[[1, 1]], Max[#[[All, 2]]]} & /@ GatherBy[ps, First]]];

Print["================================================================"];
Print["[1] dot 目标真实 d-极点 (修正提取) 与 degD"];
Print["================================================================"];
cvs = Association[Table[k -> cvOf[k], {k, targetsA}]];
tgtPoles = Association[Table[
  k -> mergePoles[Flatten[poleTab /@ cvs[k], 1]], {k, targetsA}]];
tgtDeg = Association[Table[k -> Max[degOf /@ cvs[k]], {k, targetsA}]];
allPoles = Sort[DeleteDuplicates[Flatten[Keys /@ Values[tgtPoles]]]];
Print["全部 d-极点并集: ", allPoles];
dotOf[k_] := Total[Rest[List @@ k]] - 5;
Print["按 dot 分组的极点:"];
Do[ks = Select[targetsA, dotOf[#] == dk &];
  Print["  dot=", dk, " (", Length[ks], " 目标): 极点 ",
    Sort[DeleteDuplicates[Flatten[Keys /@ tgtPoles /@ ks]]],
    "  degD 范围 ", Min[tgtDeg /@ ks], "..", Max[tgtDeg /@ ks]],
  {dk, 0, 4}];
Print["corner 极点: ", tgtPoles["j"[fam, 1, 1, 1, 1, 1]]];

Print["\n================================================================"];
Print["[2] R 元素极点扫描 + kappa=1/d 分析"];
Print["================================================================"];
dfacs = DeleteDuplicates[Flatten[
  FactorList[Denominator[Together[#]]][[All, 1]] & /@ Flatten[CMd]]];
dfacs = Select[dfacs, ! FreeQ[#, d] &];
elPoles = Sort[DeleteDuplicates[Flatten[d /. Quiet[Solve[# == 0, d]] & /@ dfacs]]];
Print["R 元素极点: ", elPoles];
Rk = CMd /. d -> 1/kappa;
(* 首非零阶: 从 kmin 起扫描 SeriesCoefficient (Exponent 对 SeriesData 给截断阶, 不可用) *)
leadOrdK[f_] := Module[{s = Series[f, {kappa, 0, 2}], k = -6},
  While[SeriesCoefficient[s, k] === 0 && k < 2, k++]; k];
elord[i_, j_] := If[CMd[[i, j]] === 0, Infinity, leadOrdK[Rk[[i, j]]]];
mo = Min[Flatten[Table[elord[i, j], {i, n}, {j, n}]]];
Print["R(1/kappa) 最低阶: ", mo, "  元素阶: ",
  Table[elord[i, j], {i, n}, {j, n}]];
Rlead = Table[If[elord[i, j] === mo,
    SeriesCoefficient[Series[Rk[[i, j]], {kappa, 0, mo + 2}], mo], 0],
  {i, n}, {j, n}] // Factor;
Print["leading 矩阵 R_{", mo, "}: ", Rlead];
Print["秩: ", MatrixRank[Rlead], "  nullity(R^T): ",
  Length[NullSpace[Transpose[Rlead]]]];
Rnext = Table[If[elord[i, j] <= mo + 1,
    SeriesCoefficient[Series[Rk[[i, j]], {kappa, 0, mo + 3}], mo + 1], 0],
  {i, n}, {j, n}] // Factor;
Print["R_{", mo + 1, "} 秩: ", MatrixRank[Rnext]];
(* c 的多项式增长首项向量 *)
leadVec[k_] := Module[{cv = cvs[k], dg},
  dg = Max[degOf /@ cv];
  {dg, Table[Coefficient[cv[[i]], d, dg], {i, n}]}];
leadAll = leadVec /@ targetsA;
maxDeg = Max[leadAll[[All, 1]]];
topVecs = Select[leadAll, #[[1]] == maxDeg &][[All, 2]];
Print["最大 degD = ", maxDeg, "  该阶首项向量数: ", Length[topVecs]];
Print["首项向量 ∈ ker Rlead^T ? ",
  Table[Together[Transpose[Rlead] . v] === ConstantArray[0, n], {v, topVecs}]];

Print["\n================================================================"];
Print["[3] Laurent 主部子空间 vs leading-order 零空间 (吸收/传播)"];
Print["================================================================"];
(* sp 处 leading-order 矩阵 *)
leadMat[sp_] := Module[{el, mo2, lo},
  lo[f_] := Module[{s = Series[f, {d, sp, 2}], k = -3},
    While[SeriesCoefficient[s, k] === 0 && k < 2, k++]; k];
  el = Table[If[CMd[[i, j]] === 0, Infinity, lo[CMd[[i, j]]]], {i, n}, {j, n}];
  mo2 = Min[el];
  If[mo2 < 0,
    Table[If[el[[i, j]] === mo2,
      SeriesCoefficient[Series[CMd[[i, j]], {d, sp, mo2 + 2}], mo2], 0],
      {i, n}, {j, n}],
    CMd /. d -> sp]];
Do[sp = d0 + 2;
  M0 = leadMat[sp];
  ker = NullSpace[Transpose[M0]];
  ks0 = Select[targetsA, KeyExistsQ[tgtPoles[#], d0] &];
  res = Table[
    m = tgtPoles[k][d0];
    Limit[(d - d0)^m cvs[k], d -> d0],
    {k, ks0}];
  absorb = Table[Together[Transpose[M0] . r] === ConstantArray[0, n], {r, res}];
  span = If[Length[res] > 0, MatrixRank[res], 0];
  Print["d0=", d0, "  sp=", sp, "  nullity=", Length[ker],
    "  极点目标数=", Length[ks0], "  残量span=", span,
    "  吸收: ", Tally[absorb]],
  {d0, allPoles}];

Print["\n================================================================"];
Print["[4] rank 目标 d-极点 (需 sr212m0_rankrules.mx)"];
Print["================================================================"];
If[FileExistsQ["sr212m0_rankrules.mx"],
  Get["sr212m0_rankrules.mx"];
  rankAssoc = Association[rankRules];
  rcvOf[k_] := Table[Coefficient[rankAssoc[k], m] /. normD, {m, mastersR}];
  Do[k = rankTargets[[i]];
    cv = rcvOf[k];
    ps = mergePoles[Flatten[poleTab /@ cv, 1]];
    Print["  ", Rest[List @@ k], "  极点: ", ps, "  degD: ", Max[degOf /@ cv]],
    {i, Length[rankTargets]}];
  (* rank 极点残量的吸收检验 *)
  rPoles = Sort[DeleteDuplicates[Flatten[Keys /@
      (mergePoles[Flatten[poleTab /@ rcvOf[#], 1]] & /@ rankTargets)]]];
  Print["rank 极点并集: ", rPoles];
  Do[sp = d0 + 2;
    M0 = leadMat[sp];
    ker = NullSpace[Transpose[M0]];
    ks0 = Select[rankTargets, KeyExistsQ[mergePoles[Flatten[poleTab /@ rcvOf[#], 1]], d0] &];
    res = Table[
      ps = mergePoles[Flatten[poleTab /@ rcvOf[k], 1]];
      m = ps[d0];
      Limit[(d - d0)^m rcvOf[k], d -> d0],
      {k, ks0}];
    absorb = Table[Together[Transpose[M0] . r] === ConstantArray[0, n], {r, res}];
    Print["  rank d0=", d0, "  sp=", sp, "  nullity=", Length[ker],
      "  目标数=", Length[ks0], "  残量span=",
      If[Length[res] > 0, MatrixRank[res], 0], "  吸收: ", Tally[absorb]],
    {d0, rPoles}],
  Print["(无 rankrules 数据, 跳过)"]];

Print["\n扩展图谱结束"];
