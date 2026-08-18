(* ============================================================ *)
(* test_direct_recon_sr212m3.wl — B 段 v2 直接采样重构 (本机版) *)
(* 更新依据 (与 test_direct_recon.wl 一致):                     *)
(*  (1) 伪极点不提前判别、不事后删除 — 全部候选保留为参数,       *)
(*      让采样方程自然解出零残量 (验证: 检查伪极点残量解 == 0)    *)
(*  (2) 不用对偶方程 + 伙伴数值 (叠床架屋) — 直接对目标 c_ν 取   *)
(*      多个固定 d 点的数值 (Blade 规则数值化作数值后端代理),     *)
(*      用结构 ansatz (吸收核参数化 + 传播自由残量 + 多项式) 重构 *)
(* ============================================================ *)
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Off[General::shdw];
dataDir = "/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/data";
fam = "SR212m3";
kinNum = {msq -> 1, s -> 3/2};
dR = Symbol["d"];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];

Get[FileNameJoin[{dataDir, "sr212m3_rules_ext.mx"}]];   (* {masters, targets, rulesExt} *)
nm = Length[masters];
$symNorm = {FIDev`msq :> msq, FIDev`s :> s, FIDev`d :> dR, "d" :> dR, $d :> dR, Global`$d :> dR};
rulesB = AssociationMap[#[[1]] -> (#[[2]] /. $symNorm) &, rulesExt];
Print["masters: ", nm, "  rules: ", Length[rulesB]];
Get[FileNameJoin[{dataDir, "sr212m3_R.mx"}]];
R22 = R /. {FIDev`msq :> msq, FIDev`s :> s, "d" :> dR, FIDev`d :> dR};
Print["R 尺寸: ", Dimensions[R22]];
R22k = Together /@ (R22 /. kinNum);

(* U 单项式移位 (仅用于候选极点界; 不用于重构方程) *)
sm = SymanzikMonomials[Topology[fam]];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];

coeffBlade[nu_List] := Module[{tgt = "j"[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, masters}]];

detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemP = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemP]];
dRmin = Min[numZ];
dLmax = If[Length[denZ] > 0, Max[denZ] - 2, Max[Sset] - 2];
Print["Sset = ", Sset];
candPoles[nu_] := Module[{r, dot, lo, hi, sh},
  r = -Total[Select[nu, # < 0 &]]; dot = Total[Max[#, 0] & /@ (nu - 1)];
  lo = dRmin - 2 r; hi = dLmax + 2 dot;
  sh = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -30, 30}]]];
  Sort[Select[sh, lo <= # <= hi &]]];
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

(* ========== 直接采样重构 (v2) ========== *)
prime = 9223372036854775783;
toFF[r_] := Mod[Numerator[r]*PowerMod[Denominator[r], -1, prime], prime];
bootDirect[nu_, degPoly0_ : 2, kmax0_ : 4, nSamp0_ : 20] := Module[
  {P, vars, cAns, allP, badD, samp, eqs, eqsM, bvec, nullSp, sol, cRec,
   kp, p, sp, kb, kd, k, i, j, n, si, sd, cTrue, kinF, ok, zeroChk,
   kmax, done, rv, nSamp},
  P = candPoles[nu];
  cTrue = coeffBlade[nu];
  If[!VectorQ[cTrue] || MemberQ[cTrue, $Missing], Print["!! 缺目标真值规则"]; Return[$Failed]];
  kinF = kinNum;
  allP = DeleteDuplicates[Join[P, P - 2, P + 2, Sset]];
  badD = DeleteDuplicates[Join[allP, allP - 2, allP + 2]];
  samp = {};
  sd = 17/5;
  While[Length[samp] < nSamp0, sd += 3/5;
    If[FreeQ[badD, sd] && ! MemberQ[badD, sd - 2], AppendTo[samp, sd]]];
  kmax = 1; done = False; cRec = $Failed;
  While[! done && kmax <= kmax0,
    vars = {};
    cAns = Table[Sum[pc[j, i] dR^j, {j, 0, degPoly0}], {i, nm}];
    Do[
      p = P[[kp]]; sp = p + 2;
      kb = absorbKer[sp]; kd = If[kb === $Failed, 0, Length[kb]];
      If[kd > 0,
        Do[cAns = cAns + (Sum[ra[p, k, j] kb[[j]], {j, kd}])/(dR - p)^k, {k, 1, kmax}];
        Do[Do[AppendTo[vars, ra[p, k, j]], {j, kd}], {k, 1, kmax}],
        Do[cAns = cAns + Table[rb[p, k, i], {i, nm}]/(dR - p)^k, {k, 1, kmax}];
        Do[Do[AppendTo[vars, rb[p, k, i]], {i, nm}], {k, 1, kmax}]],
      {kp, Length[P]}];
    Do[Do[AppendTo[vars, pc[j, i]], {i, nm}], {j, 0, degPoly0}];
    Print["  ", ToString[nu], " kmax=", kmax, " 候选 ", P, " 采样点 ", Length[samp],
      " 未知量 ", Length[vars], " 方程 ", Length[samp]*nm];
    eqs = {};
    Do[
      sd = samp[[si]];
      lv = PolynomialMod[(cAns /. dR -> sd) /. r_?Rational :> toFF[r], prime];
      rv = PolynomialMod[((cTrue /. kinF) /. dR -> sd) /. r_?Rational :> toFF[r], prime];
      Do[AppendTo[eqs, lv[[i]] - rv[[i]] == 0], {i, nm}],
      {si, Length[samp]}];
    {eqsM, bvec} = {CoefficientArrays[eqs[[All, 1]], vars][[2]], -CoefficientArrays[eqs[[All, 1]], vars][[1]]};
    rkMod = MatrixRank[eqsM, Modulus -> prime];
    If[rkMod < Length[vars],
      Print["    kmax=", kmax, " 模 p 秩 ", rkMod, " < 未知量 ", Length[vars], " 升 kmax"];
      kmax++,
      sol = Quiet[LinearSolve[eqsM, bvec, Modulus -> prime]];
      If[VectorQ[sol],
        cRec = cAns /. Association[Thread[vars -> sol]];
        done = True,
        Print["    kmax=", kmax, " 模 p 求解失败 (阶数不足?) 升 kmax"]; kmax++]]];
  If[!VectorQ[cRec], Print["  !! 重构失败"]; Return[$Failed]];
  (* 验证: 外插点 (非采样) 与 Blade 模 p 一致 *)
  vp = {29/7, 41/9, 53/11, 67/13, 19/4};
  vp = Select[vp, FreeQ[Join[badD, badD - 2, badD + 2], #] &];
  ok = True; errInfo = {};
  Do[
    sd0 = vp[[vi]];
    lv = PolynomialMod[(cRec /. dR -> sd0) /. r_?Rational :> toFF[r], prime];
    rv = PolynomialMod[((cTrue /. kinF) /. dR -> sd0) /. r_?Rational :> toFF[r], prime];
    If[! AllTrue[lv - rv, # === 0 &], ok = False; AppendTo[errInfo, sd0]],
    {vi, Length[vp]}];
  (* 伪极点残量自然归零检查 *)
  zeroChk = {};
  Do[
    p = P[[kp]]; sp = p + 2;
    kb = absorbKer[sp]; kd = If[kb === $Failed, 0, Length[kb]];
    If[kd == 0 && ! MemberQ[Sset, sp],
      rv = Table[rb[p, k, i] /. Association[Thread[vars -> sol]], {k, 1, kmax}, {i, nm}];
      If[AllTrue[Flatten[rv], # === 0 &],
        AppendTo[zeroChk, {p, "自动归零 ✓"}],
        AppendTo[zeroChk, {p, "非零!"}]]],
    {kp, Length[P]}];
  Print["  外插验证==Blade(模 p)? ", ok, "  不一致点: ", errInfo, "  kmax=", kmax,
    "  伪极点残量: ", zeroChk];
  {cRec, ok}
];

Print["== B 段 v2: 直接采样重构 (SR212m3) =="];
Print["-- dot1 {2,0,1,0,1} --"];
bootDirect[{2, 0, 1, 0, 1}];
Print["-- rank1 {1,0,1,-1,1} --"];
bootDirect[{1, 0, 1, -1, 1}];
Print["-- rank3 {1,0,1,-3,1} --"];
bootDirect[{1, 0, 1, -3, 1}];
Print["-- rank6 {1,0,1,-6,1} (60 采样点) --"];
bootDirect[{1, 0, 1, -6, 1}, 2, 4, 60];
Print["== 完成 =="];
