(* ============================================================ *)
(* sr212_stage0.wl — Stage 0: R3 重建 + 恒等式 + 锚点数据         *)
(* 输入: /mnt/h/work/tmp/sr212_rules_gen1.mx (sr212_rules_regen.wl 产物) *)
(* 输出: /mnt/h/work/tmp/sr212_stage0.mx {R3, anchors, ...}       *)
(* 运行 (WSL, 勿用 LD_PRELOAD):                                   *)
(*   wolframscript -script sr212_stage0.wl                        *)
(* ============================================================ *)
Get["/mnt/h/work/tmp/sr212_rules_gen1.mx"];

fam = "SR212m3";
kin = {msq -> 1, s -> 3/2};
pm = preferredMasters;   (* {j100, j101, j-1-11} *)
rulesJ = rulesJ;

coeff3[nu_List] := Module[{tgt = "j"[fam, Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[pm, tgt, {0}]];
  If[pos > 0, Return[UnitVector[3, pos]]];
  If[!KeyExistsQ[rulesJ, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesJ[tgt], m]], {m, pm}]];

(* ---- 1. R3 重建 (test_trueU 约定) ---- *)
ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
           {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
suppOK[sh_, nu_] := And @@ MapThread[If[#1 === 0, True, #2 =!= 0] &, {sh, nu}];
uTerms[nu0_] := Module[{out = {}},
  Do[If[suppOK[sh, nu0],
      AppendTo[out, {Times @@ MapThread[If[#1 === 0, 1, #2] &, {sh, nu0}], nu0 + sh}]],
    {sh, ushifts}];
  out];
seeds = {{1, 0, 1, 0, 0}, {1, 0, 1, 0, 1}, {1, -1, 1, -1, 1}};
R3 = Table[Sum[t[[1]] coeff3[t[[2]]], {t, uTerms[seed]}], {seed, seeds}];
If[MemberQ[R3, _Missing, Infinity], Print["[R3] MISSING rules for R3 construction!"]; Quit[]];
Print["R3 = ", MatrixForm[Factor[R3]]];
Print["det R3 = ", Factor[Det[R3]]];
Print["R3 element poles (d): ", DeleteDuplicates[Flatten[
  Quiet[If[FreeQ[Denominator[Together[#]], d], {},
          x /. Solve[Denominator[Together[#]] == 0, x]]] & /@ (Flatten[R3] /. d -> x)]]];

(* ---- 2. 恒等式检验: c_nu(d-2) . R3(d) = Sum_alpha U_alpha(nu) c_{nu+alpha}(d) ---- *)
testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = uTerms[nu0];
  c0 = coeff3[nu0];
  sumC = Sum[t[[1]] coeff3[t[[2]]], {t, terms}];
  If[MemberQ[sumC, _Missing, Infinity] || !VectorQ[c0],
    Return[<|"nu" -> nu0, "status" -> "skip-missing"|>]];
  va = Together[(c0 /. d -> d - 2) . R3 - sumC];
  <|"nu" -> nu0, "status" -> If[va === {0, 0, 0}, "OK",
      "FAIL |d=17/5|=" <> ToString[N[Max[Abs[va /. d -> 17/5]]]]]|>];

(* 主验证: 4 个 rank-3 极点目标 (伙伴全覆盖) + 3 masters (循环对照) *)
coreTests = {{1, -3, 1, 0, 1}, {1, 0, 1, -3, 1}, {1, -2, 1, -1, 1}, {1, -1, 1, -2, 1},
             {1, 0, 1, 0, 0}, {1, 0, 1, 0, 1}, {1, -1, 1, -1, 1}};
Print["\n== identity check (core: rank-3 + masters) =="];
resCore = testNu /@ coreTests;
Do[Print["  ", r["nu"], ": ", r["status"]], {r, resCore}];
(* 覆盖报告: 目标中伙伴全在 rulesJ 的个数 *)
allT = Keys[rulesJ];
coveredQ[nu0_] := AllTrue[uTerms[nu0], MemberQ[allT, "j"[fam, Sequence @@ #[[2]]]] &];
covCnt = Count[(Rest[List @@ #] & /@ Select[allT, FreeQ[#, msq] &]), nu_ /; coveredQ[nu]];
Print["\n[coverage] 伙伴全覆盖的目标数: ", covCnt, " / ",
  Length[Select[allT, FreeQ[#, msq] &]]];

(* ---- 3. 锚点数据 ---- *)
Print["\n== anchors =="];
dZeros = Sort[DeleteDuplicates[Flatten[
  Quiet[d /. Solve[Factor[Det[R3]] == 0, d]]]]];
Print["det R3 zeros: ", dZeros];
Do[
  R0 = Together[R3 /. d -> dz];
  nul = NullSpace[Transpose[R0]];
  Print["  d*=", dz, "  nullity=", Length[nul],
    If[nul === {}, "", "  ker=" <> ToString[Quiet[Rationalize[First[nul], 0]]]]],
  {dz, dZeros}];

(* ---- 4. 真值对照 (文档 SR212m3.md §3, 8-basis m1=j100, m5=j101) ---- *)
Print["\n== truth cross-check (rank-3, documented) =="];
Do[
  nu = nu0; c3 = coeff3[nu];
  If[MemberQ[c3, _Missing, Infinity], Print["target ", nu, ": MISSING rules"], 
    Print["target ", nu, ":"];
    Print["  c[j100]  = ", Factor[c3[[1]]], "   (doc: 229/4 + 16/d + 9/(3d-2))"];
    Print["  c[j101]  = ", Factor[c3[[2]]], "   (doc: 243/8 + 1/(3d-2))"];
    Print["  c[j-1-11]= ", Factor[c3[[3]]]]],
  {nu0, {{1, -3, 1, 0, 1}, {1, 0, 1, -3, 1}, {1, -2, 1, -1, 1}, {1, -1, 1, -2, 1}}}];

(* ---- 5. 极点结构汇总 (rank-3 目标, 对照文档 {0,2/3}) ---- *)
Print["\n== pole structure =="];
Do[
  c3 = coeff3[nu];
  pol = DeleteDuplicates[Flatten[
    Quiet[x /. Solve[Denominator[Together[#]] == 0, x]] & /@ (c3 /. d -> x)]];
  Print["  ", nu, ": poles = ", Sort[pol]],
  {nu, {{1, -3, 1, 0, 1}, {1, 0, 1, -3, 1}, {1, -2, 1, -1, 1}, {1, -1, 1, -2, 1}}}];

(* ---- 6. 存盘 (bootstrap 用) ---- *)
DumpSave["/mnt/h/work/tmp/sr212_stage0.mx",
  {R3, pm, kin, dZeros, rulesJ}];
Print["\n[stage0] SAVED /mnt/h/work/tmp/sr212_stage0.mx"];
Print["[stage0] ALL DONE"];
