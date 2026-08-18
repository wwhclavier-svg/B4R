mode = "laurent";
(* ---------- 1. 加载 (共用) ---------- *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};   (* 固定有理数运动学点 *)
dR = Symbol["d"];

(* 主积分集 (输入): 22 个 effMasters *)
effCache = "/root/sr212_stage0/sr212_tb123_effM22.mx";
If[FileExistsQ[effCache], Get[effCache],
  Print["ERROR: 缺少主积分集 ", effCache, " (输入要求)"];
  Quit[]];
nm = Length[effM22];
masters = effM22;
seeds = Rest /@ (List @@ # & /@ masters);

(* Blade 约化规则 (验证/伙伴/数值后端用; clean 的 numBackend 脚手架) *)
rulesCache = "/root/sr212_stage0/sr212_tb123_rules22x.mx";
If[FileExistsQ[rulesCache], Get[rulesCache],
  Print["WARNING: 缺 ", rulesCache, " — 伙伴系数/验证受限"]];

(* R(d): raising DRR。
   - laurent/kr/semi: 旧 Blade DRR 缓存 R15 (已验证基线);
   - clean: FIDev DimensionalRecurrence 产物 R22_fidev 缓存优先,
     缺缓存则内联生成 (约 10 分钟) 并 DumpSave。L(d) 同理。 *)
R15Cache = "/root/sr212_stage0/sr212_tb123_R15.mx";
RCache = "/root/sr212_stage0/sr212_tb123_R22_fidev.mx";
LCache = "/root/sr212_stage0/sr212_tb123_L22_fidev.mx";
Switch[mode,
  "clean",
    If[FileExistsQ[RCache],
      Get[RCache],   (* 副作用恢复 R22 *)
      Print["生成 raising DRR (FIDev DimensionalRecurrence, Method->Blade)..."];
      t0 = AbsoluteTime[];
      drR = TimeConstrained[DimensionalRecurrence[Topology[fam], fam, masters, seeds,
        Direction -> "Raising", Method -> "Blade"], 5400, $Aborted];
      If[drR === $Aborted || !AssociationQ[drR] || !KeyExistsQ[drR, "RaisingDRRMatrix"],
        Print["RAISING FAILED"]; Quit[]];
      R22 = drR["RaisingDRRMatrix"] /. {"d" :> dR, d :> dR};
      Print["  R(d) ", Dimensions[R22], " (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
      DumpSave[RCache, R22]];
    If[FileExistsQ[LCache],
      Get[LCache],   (* 副作用恢复 L22 *)
      Print["生成 lowering DRR (FIDev DimensionalRecurrence, Method->Blade)..."];
      t0 = AbsoluteTime[];
      drL = TimeConstrained[DimensionalRecurrence[Topology[fam], fam, masters, seeds,
        Direction -> "Lowering", Method -> "Blade"], 5400, $Aborted];
      If[drL === $Aborted || !AssociationQ[drL] || !KeyExistsQ[drL, "LoweringDRRMatrix"],
        Print["LOWERING FAILED"]; Quit[]];
      L22 = drL["LoweringDRRMatrix"] /. {"d" :> dR, d :> dR};
      Print["  L(d) ", Dimensions[L22], " (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
      DumpSave[LCache, L22]];
    (* lowering 对偶方程结论 (2026-08-17): closure R(d+2)·L(d)=I 已验证,
       纯 lowering 递推不终止; 本模式只用 R(d) 做对偶方程, L(d) 存档验证. *)
    Print["  closure 检查: ", Quiet[AllTrue[Flatten[Together[(R22 /. dR -> dR + 2) . L22 - IdentityMatrix[nm]]], # === 0 &]]],
  _,
    If[FileExistsQ[R15Cache],
      Get[R15Cache]; R22 = R15,
      Print["ERROR: 缺 ", R15Cache, " (laurent/kr/semi 模式需要)"];
      Print["  可用 clean 模式 (FIDev 生成 R/L) 或补缓存"]; Quit[]]];
Print["R(d) 尺寸: ", Dimensions[R22]];

(* ---------- 2. 共用工具 ---------- *)
R22k = Together /@ (R22 /. kinNum);

(* U 单项式移位项: {kc, ν+α}, kc = ∏_{a:α_a=1} ν_a *)
sm = SymanzikMonomials[Topology[fam]];
uTerms[nu0_] := Module[{out = {}},
  Do[
    alpha = sm[[k, 1]];
    kc = Times @@ MapThread[If[#1 === 0, 1, #2] &, {alpha, nu0}];
    If[kc =!= 0 && Length[alpha] == Length[nu0], AppendTo[out, {kc, nu0 + alpha}]],
    {k, Length[sm]}];
  out];

(* Blade 系数向量: 数值化 (代入 kinNum) — laurent/kr/clean 验证用 *)
coeffBlade[nu_List] := Module[{tgt = FIDev`FIIBP`j[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m] /. kinNum], {m, effM22}]];
(* Blade 系数向量: 符号 (不代入 kinNum) — semi/clean(numBackend) 用 *)
coeffSym[nu_List] := Module[{tgt = FIDev`FIIBP`j[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];

(* 奇异点集 S 与候选极点 P(ν) ⊆ [d_R−2·rank, d_L+2·dot] ∩ (S ∪ ±2k) *)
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

(* leading-order 矩阵 + 吸收核: ker[leadM(sp)]^T 约束极点主部 *)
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

(* 目标实际极点 + 阶数 (从 rules22x 提取; semi 模式用) *)
actualPoles[nu_] := Module[{cv = coeffSym[nu], poles, out = {}, kk, p, nminVals},
  If[!VectorQ[cv], Return[{}]];
  poles = DeleteDuplicates[Flatten[Table[
    Quiet[dR /. Solve[Denominator[Together[cv[[i]] /. kinNum]] == 0, dR]], {i, nm}]]];
  poles = Select[poles, NumericQ];
  Do[p = poles[[kk]];
    nminVals = Table[With[{ss = Quiet[Series[cv[[i]] /. kinNum, {dR, p, 4}]]},
      If[Head[ss] === SeriesData, ss[[4]], 0]], {i, nm}];
    AppendTo[out, {p, -Min[nminVals]}],
    {kk, Length[poles]}];
  out];

(* ---------- 4.5 模式 trans: 传播极点搬运 (2026-08-18) ---------- *)
(* 链结构实现:
   吸收极点 (leadM(p+2) 奇异, kd>0): 主部 ∈ ker[leadM]^T, 核基参数化 (同 laurent);
   传播极点 (kd=0): 主部由搬运公式
     PP[c_ν](p) = [Σ_α kc·PP[c_{ν+α}](p+2)] · R(p+2)^{-1}
   直接从伙伴 Laurent 代入, 不再作为自由 22 维未知量;
   极点阶数由链预言: m_p = max_α m_α − q, q = R^{-1} 在 p+2 的零点阶
   (透传点/L零点 q=1, 正则点 q=0; 无伙伴极点且 q=0 ⟹ 候选为伪极点, 直接删).
   多个伙伴链的贡献在 α 求和中线性叠加 (并集, 非直和). *)
bootTransport[nu_, degPoly0_ : 2, kAbsLimit_ : 4] := Module[
  {P, terms, Rinv, info, class, qOf, mPOf, vOf, kAbsCur, done, result, vars,
   cAns, Eexpr, eqs, eqsM, bvec, nullSp, sol, kk, p, sp, kb, kd, k, j, i, a0,
   kc, nuP, cv, riSer, pSer, mPartner, q, mP, n, cf, nv, nvL, t0, rhsBase, bad,
   pSerCache, leadExp, svec, smat, hList, TList, vList},
  P = candPoles[nu];
  terms = uTerms[nu];
  Rinv = Inverse[R22k];
  info = {};
  t0 = AbsoluteTime[];
  pSerCache = <||>;
  (* 首非零 Laurent 指数 (向量 dp=1 / 矩阵 dp=2; 全零 → Infinity 跳过) *)
  leadExp[ser_, dp_] := Min[Select[Flatten[Map[
    If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &, ser, {dp}]],
    # < Infinity &] /. {} -> {0}];
  (* 向量/矩阵在 d=sp 处 (d-sp)^k 的系数 *)
  svec[ser_, k_] := Map[If[Head[#] === SeriesData,
    With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
      If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
    If[k === 0, #, 0]] &, ser, {1}];
  smat[ser_, k_] := Map[If[Head[#] === SeriesData,
    With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
      If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
    If[k === 0, #, 0]] &, ser, {2}];
  (* 伙伴 Laurent 缓存 (键 {nuP, sp}) *)
  pSerGet[nuP_, sp_] := If[KeyExistsQ[pSerCache, {nuP, sp}], pSerCache[{nuP, sp}],
    With[{cv = coeffBlade[nuP]},
      If[VectorQ[cv] && ! MemberQ[cv, $Missing],
        pSerCache[{nuP, sp}] = Series[cv, {dR, sp, 6}],
        $Missing]]];
  (* --- 极点分类 + 传播极点搬运数据 --- *)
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
      (* 伙伴在 sp 的极点阶数 (max); 缺失伙伴跳过 (全部缺失才退回自由残量) *)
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
        (* h_j = Σ_α kc·(伙伴 α 在 sp 的 (d-sp)^j 系数); kc 加权和可能相消 ⟹
           实际主部阶数 = 最负非零 h_j 的阶 − q (而非 max 伙伴阶数 − q) *)
        hAll = Table[Total[Table[
          If[(pSer = pSerGet[terms[[a0, 2]], sp]) === $Missing, Table[0, {nm}],
            terms[[a0, 1]]*svec[pSer, j]],
          {a0, Length[terms]}]], {j, -(mPartner + q), -1}];
        mEff = Min[Select[Table[
          If[AnyTrue[hAll[[t]], # =!= 0 &], -(mPartner + q) + t - 1, 0], {t, Length[hAll]}],
          # < 0 &] /. {} -> {0}];
        mP = Max[0, mEff - q];
        mPOf[p] = mP;
        If[mP >= 1,
          hList = hAll[[mPartner - mP + 1 ;;]];
          TList = Table[smat[riSer, q + u - 1], {u, 1, mP + 1}];
          (* vList[[t]] = (d-p)^{-(mP-t+1)} 系数: v_k = Σ_j h_j·T_{k-j} *)
          vList = Table[
            Sum[hList[[jj]] . TList[[k + mP - jj + 2]], {jj, 1, k + mP + 1}],
            {k, -mP, -1}];
          vOf[p] = vList,
          vOf[p] = {}];
        AppendTo[info, {p, "prop", q, mPartner, mP}],
        AppendTo[info, {p, "prop-free", 0, mPartner, "-"}]]],
    {kk, Length[P]}];
  Print["  [trans] 极点分类 (p, 类, q, 伙伴阶, m_p): ", TableForm[info]];
  rhsBase = ConstantArray[0, nm];
  Do[kc = terms[[a0, 1]]; nuP = terms[[a0, 2]];
    If[VectorQ[coeffBlade[nuP]] && ! MemberQ[coeffBlade[nuP], $Missing],
      rhsBase = rhsBase + kc*(coeffBlade[nuP] /. dR -> dR + 2)], {a0, Length[terms]}];
  (* --- kAbs 递增: 吸收极点阶数试错 --- *)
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
          (* prop-free: 退回 laurent 式自由残量 *)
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
        (* prop: 负阶为搬运恒等式 (精确抵消), 只匹配正则阶; 常数方程须真 *)
        Do[Do[cf = Quiet[SeriesCoefficient[Eexpr[[i]], {dR, p, n}]];
          If[! FreeQ[cf, _pc | _a2 | _rr3], AppendTo[eqs, Together[cf] == 0],
            If[! Together[cf] === 0,
              Print["  [trans] 警告: 极点 ", p, " 阶 ", n, " 常数方程不成立 (搬运不一致)"]]],
          {i, nm}], {n, 0, degPoly0}]],
      {kk, Length[P]}];
    nv = Length[vars];
    nvL = Total[Table[
      If[class[p] === "absorb", Length[absorbKer[p + 2]]*kAbsCur, 22*kAbsCur], {p, P}]] +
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
    (* 校验: 传播极点主部精确抵消 (搬运公式闭包) *)
    bad = Select[P, (class[#] === "prop" && mPOf[#] >= 1 &&
      ! AllTrue[Flatten[Table[Quiet[SeriesCoefficient[
        (result . (R22k /. dR -> dR + 2) - rhsBase)[[i]], {dR, #, -1}]], {i, nm}]], #2 === 0 &]) &];
    If[Length[bad] > 0, Print["  [trans] 警告: 传播极点主部未精确抵消: ", bad]]];
  {result, kAbsCur}
];

runTransport[] := Module[{testNus, tNames, str, kk, cRec, kUsed, cTrue, ok},
  testNus = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
  tNames = {"corner", "dot1", "rank1"};
  str = "== trans 验证 (传播极点搬运, 精确有理数) ==\n";
  Do[
    {cRec, kUsed} = bootTransport[testNus[[kk]]];
    cTrue = coeffBlade[testNus[[kk]]];
    ok = VectorQ[cRec] && AllTrue[Flatten[Together[cRec - cTrue]], # === 0 &];
    str = str <> tNames[[kk]] <> " " <> ToString[testNus[[kk]]] <> ": kAbs=" <>
      ToString[kUsed] <> " 重构==Blade? " <> ToString[ok] <> "\n";
    Print[tNames[[kk]], " kAbs=", kUsed, " 重构==Blade? ", ok],
    {kk, 3}];
  Print[str]];

(* ========== 小规模验证 (2026-08-18 v3): 搬运公式 + corner 求解 ========== *)
svec0[ser_, k_] := Map[If[Head[#] === SeriesData,
  With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
    If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
  If[k === 0, #, 0]] &, ser, {1}];
smat0[ser_, k_] := Map[If[Head[#] === SeriesData,
  With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
    If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
  If[k === 0, #, 0]] &, ser, {2}];
leadExp0[ser_, dp_] := Min[Select[Flatten[Map[
  If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &, ser, {dp}]],
  # < Infinity &] /. {} -> {0}];
Rinv = Inverse[R22k];
targets = {{1, 1, 1, 1, 1, 1, 0}, {2, 1, 1, 1, 1, 1, 0}, {1, 1, 1, 1, 1, 1, -1}};
Print["== A. 搬运值 vs Blade 真值主部 (3 目标, 传播极点) =="];
t0 = AbsoluteTime[];
Do[
  nu = targets[[t]];
  P = candPoles[nu];
  terms = uTerms[nu];
  Do[
    p = P[[kp]]; sp = p + 2;
    kb = absorbKer[sp]; kd = If[kb === $Failed, 0, Length[kb]];
    If[kd > 0, Continue[]];
    riSer = Series[Rinv, {dR, sp, 6}];
    q = Max[0, leadExp0[riSer, 2]];
    mPartner = 0; nMissing = 0;
    Do[
      cv = coeffBlade[terms[[a0, 2]]];
      If[VectorQ[cv] && ! MemberQ[cv, $Missing],
        pSer = Series[cv, {dR, sp, 6}];
        mPartner = Max[mPartner, -Min[Select[Flatten[Map[
          If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &, pSer, {1}]],
          # < 0 &] /. {} -> {0}]],
        nMissing++],
      {a0, Length[terms]}];
    mP = Max[0, mPartner - q];
    cTrue = coeffBlade[nu];
    mTrue = -Min[Select[Flatten[Map[
      If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &,
      Series[cTrue, {dR, p, 6}], {1}]], # < 0 &] /. {} -> {0}];
    If[mP == 0 && mTrue == 0,
      Print[nu, " p=", p, " : 伪极点 (m_p=0, Blade 亦正则) ✓  缺失伙伴 ", nMissing];
      Continue[]];
    If[mP == 0 && mTrue > 0,
      Print[nu, " p=", p, " : !! 预言无极点但 Blade 有 ", mTrue, " 阶极点  缺失伙伴 ", nMissing];
      Continue[]];
    hList = Table[Total[Table[
      If[VectorQ[coeffBlade[terms[[a0, 2]]]] && ! MemberQ[coeffBlade[terms[[a0, 2]]], $Missing],
        terms[[a0, 1]]*svec0[Series[coeffBlade[terms[[a0, 2]]], {dR, sp, 6}], j], Table[0, {nm}]],
      {a0, Length[terms]}]], {j, -(mP + q), -1}];
    TList = Table[smat0[riSer, q + u - 1], {u, 1, mP + 1}];
    vList = Table[Sum[hList[[jj]] . TList[[k + mP - jj + 2]], {jj, 1, k + mP + 1}], {k, -mP, -1}];
    blList = Table[svec0[Series[cTrue, {dR, p, 6}], -k], {k, 1, mP}];
    diff = Flatten[Together[vList - blList]];
    ok = AllTrue[diff, # === 0 &];
    Print[nu, " p=", p, " q=", q, " m_p(预言)=", mP, " m_true(Blade)=", mTrue,
      "  搬运==Blade主部? ", ok, "  非零分量: ", Length[Select[diff, # =!= 0 &]],
      "  缺失伙伴 ", nMissing],
    {kp, Length[P]}],
  {t, Length[targets]}];
Print["A 完成 (elapsed ", Round[AbsoluteTime[] - t0], " s)"];

Print["== B. bootTransport 求解: 仅 corner =="];
t0 = AbsoluteTime[];
{cRec, kUsed} = bootTransport[{1, 1, 1, 1, 1, 1, 0}];
cTrue = coeffBlade[{1, 1, 1, 1, 1, 1, 0}];
ok = VectorQ[cRec] && AllTrue[Flatten[Together[cRec - cTrue]], # === 0 &];
Print["corner kAbs=", kUsed, " 重构==Blade? ", ok, "  (elapsed ", Round[AbsoluteTime[] - t0], " s)"];
If[! ok && VectorQ[cRec],
  d = Flatten[Together[cRec - cTrue]];
  Print["  非零残差数: ", Length[Select[d, # =!= 0 &]], "  样例: ", Take[Select[d, # =!= 0 &], Min[3, Length[Select[d, # =!= 0 &]]]]]];
Print["== 小规模测试结束 =="];
