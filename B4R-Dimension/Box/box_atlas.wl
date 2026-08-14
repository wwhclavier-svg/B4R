(* box_atlas.wl — BOX (1L4P) 家族完整图谱 (v2)
   数据: oneloop_Box_drr.mx ({CM, LM, masters}) + box_rules.mx ({rulesA, masterList, targetsAll, targInfo, kin})
   运动学: m1..4 -> 1..4, s -> 5, t -> 6
   镜像 TB123-Family-Atlas / SR212-Family-Atlas 结构 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["oneloop_Box_drr.mx"];
If[!FileExistsQ["box_rules.mx"], Print["box_rules.mx 未生成"]; Quit[]];
Get["box_rules.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
LMd = LM /. normD;
n = Length[masters];
(* 族名对齐: BladeReduce 每次调用因 Unique["eps"] 产生不同哈希族名;
   全部映射到 DRR 族名 (同一物理族) *)
drrFam = First[masters][[1]];
rulesFams = DeleteDuplicates[Cases[rulesA, j[fn_String, ___] :> fn, Infinity]];
rulesFams = Select[rulesFams, StringMatchQ[#, "FIIBP" ~~ __] &];
remap = {j[fn_String, inds__] /; MemberQ[rulesFams, fn] :> j[drrFam, inds]};
rulesA = Association[# -> (rulesA[#] /. remap) & /@ Keys[rulesA]];
If[FileExistsQ["box_rules_drr.mx"],
  Get["box_rules_drr.mx"];
  rulesFamsB = Select[DeleteDuplicates[Cases[rulesB, j[fn_String, ___] :> fn, Infinity]],
    StringMatchQ[#, "FIIBP" ~~ __] &];
  remapB = {j[fn_String, inds__] /; MemberQ[rulesFamsB, fn] :> j[drrFam, inds]};
  rulesB2 = Association[# -> (rulesB[#] /. remapB) & /@ Keys[rulesB]];
  rulesA = Join[rulesA, rulesB2]];
(* 修正 targInfo: nu 需去掉族名串 *)
targInfo = Association[];
Do[t = t0; nu = Rest[List @@ t];
  targInfo[t] = <|"nu" -> nu, "dot" -> Max[0, Total[nu] - 4],
    "shape" -> Sort[Select[nu, # >= 1 &], Greater]|>,
  {t0, targetsAll}];
coeffVec[t_] := Table[Coefficient[rulesA[t], m] /. normD, {m, masters}];
poleOrd[poly_, d0_] := Module[{sd}, sd = Quiet[Series[poly, {d, d0, 6}]];
  If[Head[sd] === SeriesData, Abs[sd[[4]]], 0]];

Print["masters = ", n, "  规则 = ", Length[rulesA]];
Print["================================================================"];
Print["[1] det R 与 det L 完整因子化"];
Print["================================================================"];
detRnum = Factor[Together[Det[Map[Together, CMd, {2}]]]];
detLnum = Factor[Together[Det[Map[Together, LMd, {2}]]]];
Print["det R = ", detRnum];
Print["det L = ", detLnum];
Print["闭合: det L(d)*det R(d+2) - 1 == 0 ? ",
  Simplify[Together[detLnum * (detRnum /. d -> d + 2)] - 1] === 0];
Print["R 元素 d-多项式? ", AllTrue[Flatten[CMd], PolynomialQ[#, d] &],
  "   线性 (R'' == 0)? ", Simplify[D[CMd, {d, 2}] === ConstantArray[0, {n, n}]]];
Print["L 元素 d-多项式? ", AllTrue[Flatten[LMd], PolynomialQ[#, d] &]];
Print["det R 次数 = ", Exponent[detRnum, d], "  = 矩阵维数 ", n, "? ",
  Exponent[detRnum, d] === n];
Print["常数因子: 23/51394560 = ", 23, "/", FactorInteger[51394560]];

Print["\n================================================================"];
Print["[2] det R 零点: 阶数 + nullity + 本征值零点阶 (谱结构)"];
Print["================================================================"];
zerosR = {2, 3, 4, 5};
Do[d0 = zerosR[[k]];
  M0 = CMd /. d -> d0;
  nul = Length[NullSpace[Transpose[M0]]];
  M1 = N[CMd /. d -> (d0 + 10^-3), 60];
  M2 = N[CMd /. d -> (d0 + 10^-6), 60];
  ev1 = Sort[Eigenvalues[M1], Abs[#1] < Abs[#2] &];
  ev2 = Sort[Eigenvalues[M2], Abs[#1] < Abs[#2] &];
  kk = Table[If[Abs[ev2[[i]]] > 10^-40 && Abs[ev1[[i]]] > 10^-40,
    Log[Abs[ev1[[i]]]/Abs[ev2[[i]]]]/Log[10^-3/10^-6], 0], {i, n}];
  nz = Count[kk, _?(# > 0.5 &)];
  ords = Sort[Round[Select[kk, # > 0.5 &]]];
  Print["d*=", d0, ": det 阶 = ", poleOrd[detRnum, d0], "  nullity(R^T) = ", nul,
    "  秩 = ", n - nul, "  零本征值数 = ", nz, "  各零点阶 = ", ords,
    "  阶数和 = ", Total[ords],
    If[Total[ords] === poleOrd[detRnum, d0] && nul === poleOrd[detRnum, d0], "  [SAT]", "  [X]"]],
  {k, Length[zerosR]}];
Print["核向量示例 (每零点第 1 个):"];
Do[d0 = zerosR[[k]];
  Print["  d*=", d0, ": ", N[First[NullSpace[Transpose[CMd /. d -> d0]]], 4]],
  {k, Length[zerosR]}];

Print["\n================================================================"];
Print["[3] det L 结构 (lowering) 与 L 的 Laurent 残量矩阵"];
Print["================================================================"];
Do[Print["L 在 d=", d0, " 的 det 极点阶 = ", poleOrd[detLnum, d0]],
  {d0, {0, 1, 2, 3, 4, 5, 6}}];
Print["L 元素极点 (探测): ",
  Table[d0 -> Max[Table[Quiet[If[Head[Series[LMd[[i, j]], {d, d0, 1}]] === SeriesData,
    -Series[LMd[[i, j]], {d, d0, 1}][[4]], 0]], {i, n}, {j, n}]],
    {d0, {0, 1, 2, 3, 4, 5}}]];
Print["det L 分子 = ", Factor[Numerator[detLnum]], "  (常数 => 无零点)"];
Print["--- L 在 det 极点 d0 的残量矩阵 L_{-1} = Limit[(d-d0)L] ---"];
Do[d0 = d0v;
  Lm1 = Quiet[Limit[(d - d0) LMd, d -> d0]];
  rkL = MatrixRank[Lm1];
  Print["d0=", d0, ": rank(L_{-1}) = ", rkL, "  (det L 极点阶 = ",
    poleOrd[detLnum, d0], " 一致? ", rkL === poleOrd[detLnum, d0],
    ");  nullity(R(d0+2)^T) = ", Length[NullSpace[Transpose[CMd /. d -> d0 + 2]]],
    "  (rank L_{-1} <= nullity R? ", rkL <= Length[NullSpace[Transpose[CMd /. d -> d0 + 2]]], ")"],
  {d0v, {0, 1, 2, 3}}];

Print["\n================================================================"];
Print["[4] R_k 分解: 各 det R 零点处 Laurent 系数矩阵的秩/nullity (R_k 零空间结构)"];
Print["================================================================"];
Do[d0 = zerosR[[k]];
  Print["--- d* = ", d0, " (det R ", poleOrd[detRnum, d0], " 阶零点) ---"];
  Do[ord = o;
    Rk = D[CMd, {d, ord}] /. d -> d0;
    rk = MatrixRank[Rk];
    Print["  R_", ord, " = R^(", ord, ")(d*)/", ord, "!: 秩 = ", rk,
      "  nullity(R_", ord, "^T) = ", n - rk],
    {o, 0, 3}],
  {k, Length[zerosR]}];

Print["\n================================================================"];
Print["[5] 约化系数 d-极点扫描 (所有目标, 按 dot/形状分组)"];
Print["================================================================"];
poleOrdersOf[expr_] := Module[{tc, den, fl, roots},
  tc = Together[expr /. normD];
  den = Denominator[tc];
  If[den === 1, Return[{}]];
  fl = FactorList[den];
  roots = {};
  Do[fac = fl[[i, 1]];
    If[!FreeQ[fac, d] && PolynomialQ[fac, d],
      sol = Quiet[Solve[fac == 0, d]];
      Do[If[IntegerQ[d /. sol[[j]]] || Head[d /. sol[[j]]] === Rational,
        Do[AppendTo[roots, d /. sol[[j]]], {fl[[i, 2]]}]], {j, Length[sol]}]],
    {i, Length[fl]}];
  Sort[roots]];
poleOrdersOfTarget[t_] := Module[{cv = coeffVec[t], ps = {}},
  Do[If[cv[[i]] =!= 0, ps = Join[ps, poleOrdersOf[cv[[i]]]]], {i, Length[cv]}];
  Sort[DeleteDuplicates[ps]]];
polesOfTarget[t_] := DeleteDuplicates[poleOrdersOfTarget[t]];
anyPole = {};
Do[dv = d0v;
  tgts = Select[targetsAll, (targInfo[#]["dot"] === dv) &];
  If[tgts === {}, Continue[]];
  Print["--- dot = ", dv, " (", Length[tgts], " 目标) ---"];
  grp = GroupBy[tgts, targInfo[#]["shape"] &];
  Do[sh = s;
    gt = grp[sh];
    po = Sort[DeleteDuplicates[Flatten[poleOrdersOfTarget /@ gt, 1]]];
    anyPole = Union[anyPole, po];
    Print["  形状 ", sh, " (", Length[gt], "): 极点 {d0 -> 阶} ", po],
    {s, Keys[grp]}],
  {dv, {0, 1, 2, 3, 4, 5, 6, 7, 8}}];
Print["\n全部目标系数 d-极点并集: ", anyPole,
  If[anyPole === {}, "  => 全部系数为 d-多项式 (无极点) [SAT]", ""]];

Print["\n================================================================"];
Print["[6] 显式约化系数示例 (Apart in d; 注意: 全部为 d-多项式)"];
Print["================================================================"];
showT[nu_, ncomp_] := Module[{t = j["BOX", Sequence @@ nu], cv, comps},
  If[!KeyExistsQ[rulesA, t], Print["无规则: ", nu]; Return[]];
  cv = coeffVec[t];
  comps = Select[Range[n], cv[[#]] =!= 0 &];
  Print["目标 ", ToString[nu], ": 非零分量 ", Length[comps], "  极点 ",
    poleOrdersOfTarget[t]];
  Do[mi = comps[[i]];
    Print["  c[", ToString[Rest[List @@ masters[[mi]]]], "] = ",
      Apart[cv[[mi]] /. normD, d]],
    {i, Min[ncomp, Length[comps]]}]];
showT[{1, 1, 1, 1}, 2];
showT[{2, 1, 1, 1}, 2];
showT[{2, 2, 1, 1}, 2];
showT[{2, 2, 2, 2}, 2];
showT[{5, 1, 1, 1}, 2];
showT[{3, 3, 3, 1}, 2];

Print["\n================================================================"];
Print["[7] 系数 d-多项式度 vs dot (统计: 每 dot 层的最大多项式度)"];
Print["================================================================"];
Do[dv = d0v;
  tgts = Select[targetsAll, (targInfo[#]["dot"] === dv) &];
  If[tgts === {}, Continue[]];
  degs = {};
  Do[t = tgts[[k]];
    cv = coeffVec[t];
    Do[If[cv[[i]] =!= 0, AppendTo[degs, Exponent[cv[[i]] /. normD, d]]], {i, n}],
    {k, Length[tgts]}];
  Print["dot=", dv, ": 系数多项式度分布 {度 -> 计数} = ",
    ReverseSortBy[Tally[degs], First]],
  {d0v, {1, 2, 3, 4, 5, 6, 7, 8}}];

Print["\n================================================================"];
Print["[8] 吸收判据扫描: 各目标 d-极点残量 vs ker[leading-order R(d0+2)]^T"];
Print["   (预期: 1 圈 generic 运动学无系数极点 => 无残量可对齐)"];
Print["================================================================"];
residVec[t_, d0_] := Module[{cv = coeffVec[t]},
  Table[If[cv[[i]] === 0, 0, Quiet[Residue[cv[[i]] /. normD, {d, d0}]]], {i, n}]];
Do[d0 = d0v;
  sp = d0 + 2;
  Msp = N[CMd /. d -> sp, 50];
  knul = Length[NullSpace[Transpose[Msp]]];
  carries = Select[targetsAll, MemberQ[polesOfTarget[#], d0] &];
  If[carries === {}, Print["d0=", d0, " (sp=", sp, ", ker ", knul, "): 无携带者 (系数无此极点)"];
    Continue[]];
  r1s = {};
  Do[t = carries[[k]];
    rv = residVec[t, d0];
    If[!AllTrue[rv, # === 0 &], AppendTo[r1s, rv]], {k, Length[carries]}];
  If[r1s === {}, Print["d0=", d0, " (sp=", sp, ", ker ", knul, "): 携带者 ", Length[carries],
      " 但残量全零 (系数正则)"];
    Continue[]];
  norms = Table[N[Norm[Msp . r1s[[k]]], 40], {k, Length[r1s]}];
  Print["d0=", d0, " (sp=", sp, ", ker ", knul, "): 残量 ", Length[r1s],
    " 个;  max||R(sp)^T r1|| = ", Max[norms]],
  {d0v, {0, 1, 2, 3, 4, 5, 6, 8}}];

Print["\n================================================================"];
Print["[9] 恒等式逐目标复核: R(d)^T c(nu)(d-2) == Sum_a nu_a c(nu+e_a)(d)"];
Print["   (U = x1+x2+x3+x4, Poch(nu,e_a) = nu_a; 符号精确验证)"];
Print["================================================================"];
checkIdent[nu_] := Module[{t = j["BOX", Sequence @@ nu], lhs, rhs},
  lhs = Transpose[CMd] . (coeffVec[t] /. d -> d - 2);
  rhs = -Sum[nu[[a]] * coeffVec[j["BOX", Sequence @@ (nu + UnitVector[4, a])]], {a, 4}];
  Simplify[Map[Together, lhs - rhs, {1}]] === ConstantArray[0, n]];
valid = Select[targetsAll,
  (With[{nu = targInfo[#]["nu"]}, AllTrue[Range[4], KeyExistsQ[rulesA,
    j["BOX", Sequence @@ (nu + UnitVector[4, #])]] &]]) &];
Print["可验证目标数: ", Length[valid], " / ", Length[targetsAll]];
fails = Select[valid, (! checkIdent[targInfo[#]["nu"]]) &];
Print["恒等式失败数: ", Length[fails]];
If[fails =!= {}, Print["失败目标: ", fails]];
Do[nu = nv;
  Print["ν=", ToString[nu], ": 恒等式成立? ",
    If[AllTrue[Range[4], KeyExistsQ[rulesA, j["BOX", Sequence @@ (nu + UnitVector[4, #])]] &],
      checkIdent[nu], "(伙伴缺失, 跳过)"]],
  {nv, {{1,1,1,1}, {2,1,1,1}, {2,2,1,1}, {2,2,2,2}, {3,3,1,1}, {3,3,3,1}}}];

Print["\n================================================================"];
Print["[10] 零点处系数向量的核约束: R(d*)^T c(nu)(d*-2) 的核正交性"];
Print["   (恒等式自动成立; 此处量化: RHS = Sum nu_a c(nu+e_a)(d*) 与 ker R(d*)^T 的夹角)"];
Print["================================================================"];
Do[d0 = zerosR[[k]];
  M0 = N[CMd /. d -> d0, 40];
  kerB = NullSpace[M0];
  viol = 0; tot = 0;
  Do[t = valid[[i]];
    nu = targInfo[t]["nu"];
    rhs = N[Sum[nu[[a]] * coeffVec[j["BOX", Sequence @@ (nu + UnitVector[4, a])]], {a, 4}] /. d -> d0, 40];
    tot++;
    Do[If[Abs[kerB[[b]] . rhs] > 10^-20, viol++], {b, Length[kerB]}],
    {i, Length[valid]}];
  Print["d*=", d0, ": 恒等式 RHS 与 ker 基内积超标数 = ", viol, " / ", tot * Length[kerB],
    "  (0 => 全部自动正交 [SAT])"],
  {k, Length[zerosR]}];
Print["\n图谱结束"];
