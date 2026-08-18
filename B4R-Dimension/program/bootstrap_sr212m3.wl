(* ============================================================ *)
(* bootstrap_sr212m3.wl — 对偶差分方程 bootstrap (SR212m3 本机版) *)
(* 数据: data/sr212m3_masters.mx (8 masters + rules)             *)
(*       data/sr212m3_R.mx (raising DRR R(d))                    *)
(* 模式: trans (传播极点搬运) — 2026-08-18 最新逻辑               *)
(* ============================================================ *)
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Off[General::shdw];
dataDir = "/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/data";
fam = "SR212m3";
kinNum = {msq -> 1, s -> 3/2};   (* 数值运动学点 (与 transport 测试一致) *)
dR = Symbol["d"];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];

(* 数据: masters + rules *)
Get[FileNameJoin[{dataDir, "sr212m3_masters.mx"}]];   (* {masters, targets, rulesAssoc} *)
nm = Length[masters];
Print["masters: ", Rest[List @@ #] & /@ masters, " (", nm, " 个)"];

(* 符号归一: rulesAssoc 里的 FIDev` 上下文符号 -> 全局 *)
$symNorm = {FIDev`msq :> msq, FIDev`s :> s, FIDev`d :> dR, "d" :> dR, $d :> dR, Global`$d :> dR};
rulesB = AssociationMap[#[[1]] -> (#[[2]] /. $symNorm) &, rulesAssoc];
Print["rules 数: ", Length[rulesB]];

(* R(d): raising DRR *)
Get[FileNameJoin[{dataDir, "sr212m3_R.mx"}]];         (* R 8x8 *)
R22 = R /. {FIDev`msq :> msq, FIDev`s :> s, "d" :> dR, FIDev`d :> dR};
Print["R 尺寸: ", Dimensions[R22]];
R22k = Together /@ (R22 /. kinNum);

(* U 单项式移位项: {(ν)^α, ν+α} — 从 SymanzikMonomials *)
sm = SymanzikMonomials[Topology[fam]];
Print["Symanzik monomials: ", sm];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];

(* Blade 系数向量 (数值运动学) *)
coeffBlade[nu_List] := Module[{tgt = "j"[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, masters}]];

(* 奇异点集 S 与候选极点 P(ν) *)
detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemP = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemP]];
dRmin = Min[numZ];
(* dLmax: L(d) 奇异点上界. detR 分母空 (纯多项式) 时 denZ={}, 退化为 Max[Sset]-2 *)
dLmax = If[Length[denZ] > 0, Max[denZ] - 2, Max[Sset] - 2];
Print["Sset = ", Sset, "  dRmin=", dRmin, "  dLmax=", dLmax];
candPoles[nu_] := Module[{r, dot, lo, hi, sh},
  r = -Total[Select[nu, # < 0 &]]; dot = Total[Max[#, 0] & /@ (nu - 1)];
  lo = dRmin - 2 r; hi = dLmax + 2 dot;
  sh = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -30, 30}]]];
  Sort[Select[sh, lo <= # <= hi &]]];

(* leading-order 矩阵 + 吸收核 *)
leadM[sp_] := Module[{den, anyPole, M},
  den = Table[Denominator[Together[R22k[[i, j]]]] /. dR -> sp, {i, nm}, {j, nm}];
  anyPole = AnyTrue[Flatten[den], # === 0 &];
  M = If[anyPole,
    Table[Quiet[Limit[(dR - sp)*R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}],
    Table[Quiet[Limit[R22k[[i, j]], dR -> sp]], {i, nm}, {j, nm}]];
  If[!FreeQ[M, ComplexInfinity | DirectedInfinity | Indeterminate], Return[$Failed]];
  M];
kerCache = <||>;
absorbKer[sp_] := (If[!KeyExistsQ[kerCache, sp],
  kerCache[sp] = Quiet[NullSpace[Transpose[leadM[sp]]]]]; kerCache[sp]);

(* ========== 搬运 (trans) 模式 ========== *)
bootTransport[nu_, degPoly0_ : 2, kAbsLimit_ : 4] := Module[
  {P, terms, Rinv, info, class, qOf, mPOf, vOf, kAbsCur, done, result, vars,
   cAns, Eexpr, eqs, eqsM, bvec, nullSp, sol, kk, p, sp, kb, kd, k, j, i, a0,
   kc, nuP, cv, riSer, pSer, mPartner, q, mP, n, cf, nv, nvL, t0, rhsBase, bad,
   pSerCache, leadExp, svec, smat, hList, TList, vList, hAll, mEff},
  P = candPoles[nu];
  terms = uTerms[nu];
  Print["候选极点 P(", nu, ") = ", P];
  Print["U 伙伴: ", terms];
  Rinv = Inverse[R22k];
  info = {};
  t0 = AbsoluteTime[];
  pSerCache = <||>;
  leadExp[ser_, dp_] := Min[Select[Flatten[Map[
    If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &, ser, {dp}]],
    # < Infinity &] /. {} -> {0}];
  svec[ser_, k_] := Map[If[Head[#] === SeriesData,
    With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
      If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
    If[k === 0, #, 0]] &, ser, {1}];
  smat[ser_, k_] := Map[If[Head[#] === SeriesData,
    With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
      If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
    If[k === 0, #, 0]] &, ser, {2}];
  pSerGet[nuP_, sp_] := If[KeyExistsQ[pSerCache, {nuP, sp}], pSerCache[{nuP, sp}],
    With[{cv = coeffBlade[nuP]},
      If[VectorQ[cv] && ! MemberQ[cv, $Missing],
        pSerCache[{nuP, sp}] = Series[cv, {dR, sp, 6}],
        $Missing]]];
  (* 极点分类 + 传播极点搬运数据 *)
  Do[
    p = P[[kk]]; sp = p + 2;
    kb = absorbKer[sp];
    kd = If[kb === $Failed, 0, Length[kb]];
    If[kd > 0,
      class[p] = "absorb";
      AppendTo[info, {p, "absorb", kd}],
      class[p] = "prop";
      riSer = Series[Rinv, {dR, sp, 6}];
      q = leadExp[riSer, 2];
      If[q < 0, Print["  [trans] 警告: sp=", sp, " Rinv 有极点 (应属吸收), 按 q=0"]; q = 0];
      qOf[p] = q;
      mPartner = 0; nMissing = 0;
      Do[
        kc = terms[[a0, 1]]; nuP = terms[[a0, 2]];
        pSer = pSerGet[nuP, sp];
        If[pSer === $Missing,
          nMissing++,
          mPartner = Max[mPartner, -Min[Select[
            Flatten[Map[If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &, pSer, {1}]],
            # < 0 &] /. {} -> {0}]]],
        {a0, Length[terms]}];
      If[nMissing > 0, Print["  [trans] 提示: 极点 p=", p, " 有 ", nMissing, " 个伙伴无数据 (跳过)"]];
      If[class[p] === "prop" && nMissing == Length[terms],
        Print["  [trans] 警告: 极点 p=", p, " 全部伙伴无数据 — 退回自由残量"];
        class[p] = "prop-free"];
      If[class[p] === "prop",
        hAll = Table[Total[Table[
          If[(pSer = pSerGet[terms[[a0, 2]], sp]) === $Missing, Table[0, {nm}],
            terms[[a0, 1]]*svec[pSer, j]],
          {a0, Length[terms]}]], {j, -(mPartner + q), -1}];
        mEff = Min[Select[Table[
          If[AnyTrue[hAll[[t]], # =!= 0 &], -(mPartner + q) + t - 1, 0], {t, Length[hAll]}],
          # < 0 &] /. {} -> {0}];
        mP = Max[0, -mEff - q];
        mPOf[p] = mP;
        If[mP >= 1,
          hList = hAll[[mPartner - mP + 1 ;;]];
          TList = Table[smat[riSer, q + u - 1], {u, 1, mP + 1}];
          vList = Table[
            Sum[hList[[jj]] . TList[[k + mP - jj + 2]], {jj, 1, k + mP + 1}],
            {k, -mP, -1}];
          vOf[p] = vList,
          vOf[p] = {}];
        AppendTo[info, {p, "prop", q, mPartner, mP}],
        AppendTo[info, {p, "prop-free", 0, mPartner, "-"}]]],
    {kk, Length[P]}];
  Print["  [trans] 极点分类: ", TableForm[info]];
  rhsBase = ConstantArray[0, nm];
  Do[kc = terms[[a0, 1]]; nuP = terms[[a0, 2]];
    If[VectorQ[coeffBlade[nuP]] && ! MemberQ[coeffBlade[nuP], $Missing],
      rhsBase = rhsBase + kc*(coeffBlade[nuP] /. dR -> dR + 2)], {a0, Length[terms]}];
  kAbsCur = 1; done = False; result = $Failed;
  While[! done && kAbsCur <= kAbsLimit,
    vars = {};
    cAns = Table[Sum[pc[j, i] dR^j, {j, 0, degPoly0}], {i, nm}];
    Do[
      p = P[[kk]];
      If[class[p] === "absorb",
        kb = absorbKer[p + 2]; kd = Length[kb];
        Do[cAns = cAns + (Sum[a2[p, k, j] kb[[j]], {j, kd}])/(dR - p)^k, {k, 1, kAbsCur}];
        Do[Do[AppendTo[vars, a2[p, k, j]], {j, kd}], {k, 1, kAbsCur}],
        If[class[p] === "prop",
          If[mPOf[p] >= 1,
            Do[cAns = cAns + vOf[p][[-k]]/(dR - p)^k, {k, 1, mPOf[p]}]],
          Do[cAns = cAns + Table[rr3[p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kAbsCur}];
          Do[Do[AppendTo[vars, rr3[p, k, i]], {i, nm}], {k, 1, kAbsCur}]]],
      {kk, Length[P]}];
    Do[Do[AppendTo[vars, pc[j, i]], {i, nm}], {j, 0, degPoly0}];
    Eexpr = cAns . (R22k /. dR -> dR + 2) - rhsBase;
    eqs = {};
    Do[
      p = P[[kk]];
      If[class[p] === "absorb" || class[p] === "prop-free",
        Do[Do[cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
          If[! FreeQ[cf, _pc | _a2 | _rr3], AppendTo[eqs, Together[cf] == 0]], {i, nm}],
          {n, -kAbsCur - 1, degPoly0}],
        Do[Do[cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
          If[! FreeQ[cf, _pc | _a2 | _rr3], AppendTo[eqs, Together[cf] == 0],
            If[! Together[cf] === 0,
              Print["  [trans] 警告: 极点 ", p, " 阶 ", n, " 常数方程不成立 (搬运不一致)"]]],
          {i, nm}], {n, 0, degPoly0}]],
      {kk, Length[P]}];
    nv = Length[vars];
    nvL = Total[Table[
      If[class[p] === "absorb", Length[absorbKer[p + 2]]*kAbsCur, nm*kAbsCur], {p, P}]] +
      (degPoly0 + 1)*nm;
    Print["  ", ToString[nu], " kAbs=", kAbsCur, " 未知量 ", nv, " (laurent 式 ", nvL,
      ", 减 ", Round[100 (1 - nv/nvL)], "%)  方程 ", Length[eqs],
      "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
    {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
    nullSp = NullSpace[eqsM];
    If[Length[nullSp] == 0,
      sol = Quiet[LinearSolve[eqsM, bvec]];
      If[VectorQ[sol],
        result = cAns /. Association[Thread[vars -> sol]];
        done = True,
        kAbsCur++],
      kAbsCur++];
    If[! done, Print["  ", ToString[nu], " kAbs=", kAbsCur - 1, " 解空间 ", Length[nullSp], " 升 kAbs"]];
  ];
  If[VectorQ[result],
    bad = Select[P, (class[#] === "prop" && mPOf[#] >= 1 &&
      ! AllTrue[Flatten[Table[Quiet[SeriesCoefficient[
        (result . (R22k /. dR -> dR + 2) - rhsBase)[[i]], {dR, #, -1}]], {i, nm}]], #2 === 0 &]) &];
    If[Length[bad] > 0, Print["  [trans] 警告: 传播极点主部未精确抵消: ", bad]]];
  {result, kAbsCur}
];

(* ========== 运行: SR212m3 目标 ========== *)
(* 目标: 非 master 积分. 选 corner {1,1,1,1,1} 本身是 master → 选非平凡目标:
   dot1 {2,0,1,0,1}, rank1 {1,0,1,-1,1}, 高 rank {1,0,1,-3,1} *)
runTransport[] := Module[{testNus, tNames, str, kk, cRec, kUsed, cTrue, ok},
  testNus = {{2, 0, 1, 0, 1}, {1, 0, 1, -1, 1}, {1, 0, 1, -3, 1}};
  tNames = {"dot1", "rank1", "rank3"};
  str = "== SR212m3 trans 验证 (传播极点搬运, 精确有理数) ==\n";
  Do[
    {cRec, kUsed} = bootTransport[testNus[[kk]]];
    cTrue = coeffBlade[testNus[[kk]]];
    ok = VectorQ[cRec] && AllTrue[Flatten[Together[cRec - cTrue]], # === 0 &];
    str = str <> tNames[[kk]] <> " " <> ToString[testNus[[kk]]] <> ": kAbs=" <>
      ToString[kUsed] <> " 重构==Blade? " <> ToString[ok] <> "\n";
    Print[tNames[[kk]], " kAbs=", kUsed, " 重构==Blade? ", ok],
    {kk, 3}];
  Print[str]];
runTransport[];
Print["== 完成 (mode: trans, SR212m3) =="];
