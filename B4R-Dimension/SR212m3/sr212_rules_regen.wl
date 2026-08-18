(* ============================================================ *)
(* sr212_rules_regen.wl — SR212m3 ISP 约化规则再生 (2026-08-17)  *)
(* 背景: 原规则 .mx (sr212_3m_isp_rules_v*.mx 等) 已丢失, 用     *)
(* Blade 原生 API (BLFamilyDefine/BLReduce) 重建 Track A 所需:   *)
(*   - v3 目标集 (dot<=2, rank1-3/rank<=2 for dot>=1)            *)
(*   - 4 个 rank-3 极点目标 + 其 raising 伙伴                     *)
(*   - 3 masters 的 raising 伙伴 (R3 构造用) + extra             *)
(* 运行 (WSL, 勿用 LD_PRELOAD — 会破坏许可证):                   *)
(*   wolframscript -script sr212_rules_regen.wl                  *)
(* 输出: /mnt/h/work/tmp/sr212_rules_gen1.mx                     *)
(*       {rulesJ, preferredMasters, blMasters, kin}              *)
(* ============================================================ *)
Get["/root/blade/Blade.wl"];

fam = "SR212m3"; blFam = SR212m3B;
kin = {msq -> 1, s -> 3/2};
pd = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};

(* ---- 1. Blade family (不加载 FIDev: j 保持 Global, 键一致) ---- *)
Blade`BLFamilyDefine[blFam, 4 - 2*eps, pd, {l1, l2}, {p}, {}, {p^2 -> s},
  {1, 0, 1, 0, 1}, kin];
Print["[setup] Blade family defined: ", blFam];

toBL["j"[fam, n__]] := Blade`BL[blFam, {n}];
toJ[Blade`BL[blFam, idx_]] := "j"[fam, Sequence @@ idx];

(* ---- 2. 目标集 ---- *)
preferredMasters = {"j"[fam, 1, 0, 1, 0, 0], "j"[fam, 1, 0, 1, 0, 1], "j"[fam, 1, -1, 1, -1, 1]};
genV3[] := Module[{list = {}, n1, n2, n3, n4, n5, dot, rank},
  Do[
    dot = (n1 - 1) + (n3 - 1) + (n5 - 1);
    If[dot < 0 || dot > 2, Continue[]];
    rank = Abs[n2] + Abs[n4];
    If[rank < 1 || rank > 3, Continue[]];
    If[dot >= 1 && rank > 2, Continue[]];
    AppendTo[list, "j"[fam, n1, n2, n3, n4, n5]],
    {n1, 1, 3}, {n3, 1, 3}, {n5, 1, 3}, {n2, -3, 0}, {n4, -3, 0}];
  DeleteDuplicates[list]];
v3 = genV3[];
rank3 = {"j"[fam, 1, -3, 1, 0, 1], "j"[fam, 1, 0, 1, -3, 1],
         "j"[fam, 1, -2, 1, -1, 1], "j"[fam, 1, -1, 1, -2, 1]};
ushifts = {{1, 0, 1, 0, 0}, {1, 0, 0, 1, 0}, {0, 1, 1, 0, 0}, {0, 1, 0, 1, 0},
           {1, 0, 0, 0, 1}, {0, 1, 0, 0, 1}, {0, 0, 1, 0, 1}, {0, 0, 0, 1, 1}};
suppOK[sh_, nu_] := And @@ MapThread[If[#1 === 0, True, #2 =!= 0] &, {sh, nu}];
(* partners: 输入为 j[fam, ...] 表达式; 提取指标列表再移位 *)
partners[jj_ /; Head[jj] === "j"] := Module[{nu = Drop[List @@ jj, 1], p = {}},
  Do[If[suppOK[sh, nu], AppendTo[p, "j"[fam, Sequence @@ (nu + sh)]], Nothing], {sh, ushifts}];
  p];
targets = DeleteDuplicates[Flatten[
  {v3, preferredMasters, rank3,
   partners /@ (preferredMasters ~Join~ rank3)}]];
Print["[targets] total: ", Length[targets], "  (v3: ", Length[v3], ", rank3: ", Length[rank3],
      ", partners: ", Length[DeleteDuplicates[Flatten[partners /@ (preferredMasters ~Join~ rank3)]]], ")"];

(* ---- 3. 不连通 ({1,3}-only) 目标: 解析 tadpole 递推 ---- *)
discQ["j"[fam, n1_, 0, n3_, 0, 0]] := True;
discQ[_] := False;
tadProd[n_, m2_] := Product[If[n > 1, (d - 2 k)/(2 k m2), 1], {k, 1, n - 1}];
analyticRules = Association[];
Do[
  If[discQ[t],
    With[{n1 = t[[2]], n3 = t[[4]]},
      analyticRules[t] = Together[tadProd[n1, msq] * tadProd[n3, msq] /. kin] *
        "j"[fam, 1, 0, 1, 0, 0]]],
  {t, targets}];
Print["[analytic] disconnected targets handled: ", Length[analyticRules],
      "  e.g. j[2,0,2,0,0] -> ",
      analyticRules["j"[fam, 2, 0, 2, 0, 0]]];

(* ---- 4. Blade 约化 (连通、非 master 目标) ---- *)
(* ⚠ Blade 缓存按物理族(传播子)做键: 相同族的 BLReduce 后续调用返回整张缓存表,
   输入被忽略。必须在全新工作目录跑一次性批量约化 (返回与输入对齐的表达式列表)。 *)
redTargets = Select[targets, !MemberQ[preferredMasters, #] && !discQ[#] &];
Print["[reduce] connected non-master targets: ", Length[redTargets]];
t0 = AbsoluteTime[];
res = TimeConstrained[Blade`BLReduce[toBL /@ redTargets], 36000, $Aborted];
If[res === $Aborted, Print["[reduce] TIMEOUT"]; Quit[]];
Print["[reduce] done in ", Round[AbsoluteTime[] - t0], " s; got ", Length[res], " results"];

rulesJ = Association[];
If[ListQ[res] && Length[res] == Length[redTargets],
  Do[
    tgt = redTargets[[i]];
    expr = res[[i]] /. Blade`BL[blFam, idx_] :> "j"[fam, Sequence @@ idx];
    exprD = Together[expr /. eps -> (4 - d)/2] /. {x_Symbol /; SymbolName[x] === "d" :> d};
    rulesJ[tgt] = exprD,
    {i, Length[redTargets]}],
  Print["[reduce] MISALIGNED: got ", Length[res], " for ", Length[redTargets],
    " — 须在全新目录重跑(Blade 缓存污染)"];
  Print["[reduce] sample raw[1]: ", Short[First[res], 3]];
  Quit[]];

(* ---- 5. masters 自身的规则 = 单位向量 (3-basis); 合并解析规则 ---- *)
Do[rulesJ[m] = m, {m, preferredMasters}];
Do[If[KeyExistsQ[analyticRules, t], rulesJ[t] = analyticRules[t]], {t, Keys[analyticRules]}];

(* 文档真值抽查 (SR212m3.md §3): c_{j100} = 229/4 + 16/d + 9/(3d-2), c_{j101} = 243/8 + 1/(3d-2) *)
Print["\n== doc-truth spot check =="];
c1 = Table[Together[Coefficient[rulesJ["j"[fam, 1, -3, 1, 0, 1]], m]], {m, preferredMasters}];
Print["  c[j100]   = ", Factor[c1[[1]]], "   vs 229/4 + 16/d + 9/(3d-2)"];
Print["  c[j101]   = ", Factor[c1[[2]]], "   vs 243/8 + 1/(3d-2)"];
Print["  match j100? ", Factor[c1[[1]] - (229/4 + 16/d + 9/(3d-2))] === 0];
Print["  match j101? ", Factor[c1[[2]] - (243/8 + 1/(3d-2))] === 0];

(* ---- 6. 3-basis 系数提取 + 检查其他 master 污染 ---- *)
blMasters = Blade`BLFamilyInf[blFam]["Masters"];
Print["[masters] Blade family masters: ", Length[blMasters], " -> ", toJ /@ blMasters];
otherMasters = DeleteDuplicates[Flatten[
  Cases[#, "j"[fam, __], Infinity] & /@ Values[rulesJ]]];
Print["[masters] masters appearing in reductions (union): ",
  Length[otherMasters], " -> ", otherMasters];

coeff3[nu_] := Module[{tgt = "j"[fam, Sequence @@ nu], expr},
  If[MemberQ[preferredMasters, tgt], Return[UnitVector[3, FirstPosition[preferredMasters, tgt][[1]]]]];
  If[!KeyExistsQ[rulesJ, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesJ[tgt], m]], {m, preferredMasters}]];

(* ---- 7. 输出样例 + 极点结构 ---- *)
Print["\n== samples =="];
Do[
  Print["  ", nu, ": c = ", coeff3[nu]],
  {nu, {{1, -3, 1, 0, 1}, {1, 0, 1, -3, 1}, {1, -2, 1, -1, 1}, {1, -1, 1, -2, 1}}}];
Print["\n== pole structure (rank-3 targets) =="];
Do[
  c3 = coeff3[nu];
  pol = DeleteDuplicates[Flatten[
    Quiet[x /. Solve[Denominator[Together[#]] == 0, x]] & /@ (c3 /. d -> x)]];
  Print["  ", nu, ": poles(d) = ", Sort[pol]],
  {nu, {{1, -3, 1, 0, 1}, {1, 0, 1, -3, 1}, {1, -2, 1, -1, 1}, {1, -1, 1, -2, 1}}}];

(* ---- 8. 存盘 ---- *)
DumpSave["/mnt/h/work/tmp/sr212_rules_gen1.mx", {rulesJ, preferredMasters, blMasters, kin}];
Print["\n[gen1] SAVED /mnt/h/work/tmp/sr212_rules_gen1.mx   (rules: ", Length[rulesJ], ")"];
Print["[gen1] ALL DONE"];
