(* ============================================================ *)
(* test_sr212_transport_local.wl — SR212m3 搬运验证 (本机版)     *)
(* 目标 {1,0,1,-6,1} (rank-6): 真实传播极点 -2 (sp=0), -4/3 (sp=2/3) *)
(* 基: 本机 8-master 基; R(d): data/sr212m3_R.mx (FIDev 生成)     *)
(* ============================================================ *)
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Off[General::shdw];
dataDir = "/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/data";
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}
]];
fam = "SR212m3";
numericRules = {msq -> 1, s -> 3/2};
dR = Symbol["d"];

(* 本机数据: masters + R(d) *)
Get[FileNameJoin[{dataDir, "sr212m3_masters.mx"}]];  (* {masters, targets, rulesAssoc} *)
Get[FileNameJoin[{dataDir, "sr212m3_R.mx"}]];        (* R 8x8 符号 *)
R3 = R;  (* 统一命名 *)
nm = Length[masters];
Print["masters: ", Rest[List @@ #] & /@ masters];
Print["R 尺寸: ", Dimensions[R3]];
dZeros = Select[DeleteDuplicates[Flatten[{dR /.
  Solve[Numerator[Together[Det[R3 /. {FIDev`msq -> 1, FIDev`s -> 3/2}]]] == 0, dR]}]], NumericQ];
Print["det R3 零点 (数值点 msq=1,s=3/2): ", Sort[dZeros]];

nu0 = {1, 0, 1, -6, 1};
ushifts = {{1,0,1,0,0}, {1,0,0,1,0}, {0,1,1,0,0}, {0,1,0,1,0},
           {1,0,0,0,1}, {0,1,0,0,1}, {0,0,1,0,1}, {0,0,0,1,1}};
suppOK[sh_, nu_] := And @@ MapThread[If[#1 === 0, True, #2 =!= 0] &, {sh, nu}];
uTerms[nu0_] := Module[{out = {}},
  Do[If[suppOK[sh, nu0],
      AppendTo[out, {Times @@ MapThread[If[#1 === 0, 1, #2] &, {sh, nu0}], nu0 + sh}]],
    {sh, ushifts}];
  out];
terms = uTerms[nu0];
Print["U 伙伴 (", Length[terms], "): ", terms];
targets = DeleteDuplicates[Join[{"j"[fam, Sequence @@ nu0]},
  ("j"[fam, Sequence @@ #[[2]]] & /@ terms)]];
Print["targets: ", Length[targets]];

(* BladeReduce: 用本机 8 masters *)
t0 = AbsoluteTime[];
res = TimeConstrained[
  BladeReduce[Topology["SR212m3", numericRules], targets, masters, "Numeric" -> numericRules],
  7200, $Aborted];
If[res === $Aborted, Print["TIMEOUT"]; Quit[]];
If[!AssociationQ[res] || !KeyExistsQ[res, "Rules"], Print["FAILED: ", res]; Quit[]];
rulesA = Association[res["Rules"]];
Print["BladeReduce 完成 (elapsed ", Round[AbsoluteTime[] - t0], " s), rules: ", Length[rulesA]];
$dNorm = {$d :> dR, Global`$d :> dR, $d :> dR};
rulesD = AssociationMap[#[[1]] -> (#[[2]] /. $dNorm) &, rulesA];
rulesD = AssociationMap[#[[1]] -> (#[[2]] /. {"d" :> dR, Global`d :> dR}) &, rulesD];

coeff[nu_List] := Module[{tgt = "j"[fam, Sequence @@ nu], pos},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesD, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesD[tgt], m]], {m, masters}]];

(* 工具: Laurent 系数提取 *)
svec0[ser_, k_] := Map[If[Head[#] === SeriesData,
  With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
    If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
  If[k === 0, #, 0]] &, ser, {1}];
smat0[ser_, k_] := Map[If[Head[#] === SeriesData,
  With[{cf = #[[3]], nmin = #[[4]], den = #[[6]]},
    If[IntegerQ[nmin/den] && nmin/den <= k <= #[[5]], cf[[k - nmin/den + 1]], 0]],
  If[k === 0, #, 0]] &, ser, {2}];
leadExp[ser_, dp_] := Min[Select[Flatten[Map[
  If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &, ser, {dp}]],
  # < Infinity &] /. {} -> {0}];
orderAt[cv_, p_] := -Min[Select[Flatten[Map[
  If[Head[#] === SeriesData, #[[4]]/#[[6]], If[# === 0, Infinity, 0]] &,
  Series[cv, {dR, p, 6}], {1}]], # < 0 &] /. {} -> {0}];

(* ========== 搬运验证 ========== *)
Print["== 搬运验证: 目标 {1,0,1,-6,1} =="];
cnu = coeff[nu0];
If[MemberQ[cnu, _Missing, Infinity], Print["!! 缺目标规则"]; Quit[]];
Print["c_nu 真值极点: ",
  Select[DeleteDuplicates[Flatten[Table[Quiet[dR /. Solve[Denominator[Together[cnu[[i]]]] == 0, dR]], {i, nm}]]], NumericQ]];
Rk = R3 /. {FIDev`msq -> 1, FIDev`s -> 3/2};  (* 数值运动学点 *)
Rinv = Inverse[Rk];
candP = {-4, -2, -4/3, -2/3, 0, 2/3, 1};   (* 候选极点 (rank-6 链) *)
(* 吸收判据: sp ∈ dZeros ⟹ 吸收; 否则传播 *)
Do[
  p = candP[[kp]]; sp = p + 2;
  If[MemberQ[dZeros, sp],
    Print[nu0, " p=", p, " : 吸收 (sp=", sp, " ∈ dZeros)"];
    Continue[]];
  (* 传播极点: 搬运 *)
  riSer = Series[Rinv, {dR, sp, 6}];
  q = Max[0, leadExp[riSer, 2]];
  mPartner = Max[0, Max[Table[orderAt[coeff[terms[[a0, 2]]], sp], {a0, Length[terms]}]]];
  hAll = Table[Total[Table[
    terms[[a0, 1]]*svec0[Series[coeff[terms[[a0, 2]]], {dR, sp, 6}], j],
    {a0, Length[terms]}]], {j, -(mPartner + q), -1}];
  mEff = Min[Select[Table[
    If[AnyTrue[hAll[[tt]], # =!= 0 &], -(mPartner + q) + tt - 1, 0], {tt, Length[hAll]}],
    # < 0 &] /. {} -> {0}];
  mP = Max[0, -mEff - q];
  mTrue = orderAt[cnu, p];
  If[mP == 0 && mTrue == 0,
    Print[nu0, " p=", p, " : 伪极点 (m_p=0, Blade 亦正则) ✓"];
    Continue[]];
  If[mP == 0 && mTrue > 0,
    Print[nu0, " p=", p, " : !! 预言无极点但 Blade 有 ", mTrue, " 阶极点"];
    Continue[]];
  hList = hAll[[mPartner - mP + 1 ;;]];
  TList = Table[smat0[riSer, q + u - 1], {u, 1, mP + 1}];
  vList = Table[Sum[hList[[jj]] . TList[[k + mP - jj + 2]], {jj, 1, k + mP + 1}], {k, -mP, -1}];
  blList = Table[svec0[Series[cnu, {dR, p, 6}], -k], {k, 1, mP}];
  diff = Flatten[Together[vList - blList]];
  ok = AllTrue[diff, # === 0 &];
  Print[nu0, " p=", p, " q=", q, " m_p(预言)=", mP, " m_true(Blade)=", mTrue,
    "  搬运==Blade主部? ", ok, "  非零分量: ", Length[Select[diff, # =!= 0 &]]],
  {kp, Length[candP]}];
Print["== SR212 搬运测试结束 =="];
