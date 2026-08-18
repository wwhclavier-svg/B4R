(* ============================================================ *)
(* test_direct_recon.wl — B 段 v2: 直接采样重构 (2026-08-18)    *)
(* 更新依据:                                                    *)
(*  (1) 伪极点不提前判别、不事后删除 — 全部候选保留为参数,       *)
(*      让采样方程自然解出零残量 (验证: 检查伪极点残量解 == 0)    *)
(*  (2) 不用对偶方程 + 伙伴数值 (叠床架屋) — 直接对目标 c_ν 取    *)
(*      多个固定 d 点的数值 (Blade 规则数值化作数值后端代理),     *)
(*      用结构 ansatz (吸收核参数化 + 传播自由残量 + 多项式) 重构 *)
(* ============================================================ *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
dR = Symbol["d"];
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
nm = Length[effM22];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
R22k = Together /@ (R22 /. kinNum);
sm = SymanzikMonomials[Topology[fam]];
uTerms[nu0_] := Module[{out = {}},
  Do[alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];
coeffBlade[nu_List] := Module[{tgt = FIDev`FIIBP`j[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, effM22}]];
detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemP = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemP]];
dRmin = Min[numZ]; dLmax = Max[denZ] - 2;
candPoles[nu_] := Module[{r, dot, lo, hi, sh},
  r = -nu[[7]]; dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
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

(* ========== 直接采样重构 ========== *)
prime = 9223372036854775783;
toFF[r_] := Mod[Numerator[r]*PowerMod[Denominator[r], -1, prime], prime];
bootDirect[nu_, degPoly0_ : 2, kmax0_ : 4] := Module[
  {P, vars, cAns, allP, badD, samp, eqs, eqsM, bvec, nullSp, sol, cRec,
   kp, p, sp, kb, kd, k, i, j, n, si, sd, cTrue, kinF, ok, zeroChk,
   kmax, done, rv, nSamp},
  P = candPoles[nu];
  cTrue = coeffBlade[nu];
  kinF = {FIDev`FIFam`s -> 3, FIDev`FIFam`s1 -> 2, FIDev`FIFam`s2 -> 4};
  (* 采样点: 避开全部候选极点与 ±2 平移 (固定 20 点, 覆盖 kmax<=4 的参数) *)
  allP = DeleteDuplicates[Join[P, P - 2, P + 2, Sset]];
  badD = DeleteDuplicates[Join[allP, allP - 2, allP + 2]];
  samp = {};
  sd = 17/5;
  While[Length[samp] < 20, sd += 3/5;
    If[FreeQ[badD, sd] && ! MemberQ[badD, sd - 2], AppendTo[samp, sd]]];
  (* kmax 从 1 试错递增: 无解(阶数不足→不一致)或欠定 → 升 *)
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
    (* 有限域组装 (PolynomialMod): 采样值/系数取模 p, 未知量保留符号 *)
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
  (* 验证: 重构函数在非采样点与 Blade 模 p 值一致 (有限域外插检验) *)
  vp = {29/7, 41/9, 53/11, 67/13, 19/4};
  vp = Select[vp, FreeQ[Join[badD, badD - 2, badD + 2], #] &];
  ok = True; errInfo = {};
  Do[
    sd0 = vp[[vi]];
    lv = PolynomialMod[(cRec /. dR -> sd0) /. r_?Rational :> toFF[r], prime];
    rv = PolynomialMod[((cTrue /. kinF) /. dR -> sd0) /. r_?Rational :> toFF[r], prime];
    If[! AllTrue[lv - rv, # === 0 &], ok = False; AppendTo[errInfo, sd0]],
    {vi, Length[vp]}];
  (* 伪极点残量是否自然为零: 检查传播候选 (sp ∉ S) 的残量解 (模 p) *)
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

Print["== B 段 v2: 直接采样重构 (corner) =="];
bootDirect[{1, 1, 1, 1, 1, 1, 0}];
Print["== 完成 =="];
