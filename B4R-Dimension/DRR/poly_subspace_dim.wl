(* poly_subspace_dim.wl — v2: 多项式部分系数 {P_n} 张成空间维数 (1 维命题) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};

Get["../SR212m3/sr212_3m_highdotrank.mx"];
hr = rulesA; Clear[rulesA, mast, effM];

polyCoeffs[expr_] := Module[{tc, num, den, q},
  tc = Together[expr] /. kinH /. $d -> d;
  If[tc === 0, Return[{}]];
  num = Numerator[tc]; den = Denominator[tc];
  If[!PolynomialQ[num, d] || !PolynomialQ[den, d], Return[{}]];
  q = PolynomialQuotient[num, den, d];
  If[q === 0, Return[{}]];
  CoefficientList[q, d]
];

numRank[mat_List] := Module[{sv},
  sv = SingularValueList[N[mat, 40]];
  Length[Select[sv, # > 10^-8*Max[sv] &]]
];

(* 收集: {idx, dot, i, polyCoeffs} *)
data = {};
Do[
  tg = tg0;
  idx = Rest[List @@ tg];
  dot = (idx[[1]] - 1) + (idx[[3]] - 1) + (idx[[5]] - 1);
  expr = hr[tg];
  Do[
    pc = polyCoeffs[Coefficient[expr, masters[[i]]]];
    If[pc =!= {}, AppendTo[data, {idx, dot, i, pc}]],
    {i, 8}],
  {tg0, targets}];
Print["collected polynomial parts: ", Length[data]];

(* 每目标的 leading 8-向量 (最高次系数) *)
leadOf[dd_] := Module[{idxs, cc8, sel},
  idxs = DeleteDuplicates[Select[data, #[[2]] == dd &][[All, 1]]];
  Table[
    cc8 = Table[0.0, {8}];
    Do[
      sel = Select[data, #[[1]] == idxs[[k]] && #[[3]] == i &];
      If[sel =!= {}, cc8[[i]] = Last[sel[[1, 4]]]],
      {i, 8}];
    cc8,
    {k, Length[idxs]}]
];

Print["### [A] leading 8-vectors (highest power) rank (1 维命题 = rank 1) ###"];
Do[
  lv = leadOf[dd];
  lv = Select[lv, Norm[#] > 10^-10 &];
  Print["  dot=", dd, ": ", Length[lv], " targets,  rank = ", numRank[lv]],
  {dd, {3, 4}}];

Print["### [B] full polynomial coeff vectors (8-comp x powers) rank ###"];
Do[
  dd = dot0;
  idxs = DeleteDuplicates[Select[data, #[[2]] == dd &][[All, 1]]];
  full = {};
  Do[
    v = {};
    Do[
      sel = Select[data, #[[1]] == idxs[[k]] && #[[3]] == i &];
      If[sel === {}, AppendTo[v, Table[0, {dd + 1}]],
        AppendTo[v, PadRight[sel[[1, 4]], dd + 1]]],
      {i, 8}];
    AppendTo[full, Flatten[v]],
    {k, Length[idxs]}];
  Print["  dot=", dd, ": ", Length[full], " targets,  rank = ", numRank[full],
    "  (vec len ", Length[full[[1]]], ")"],
  {dot0, {3, 4}}];

Print["### [C] leading direction ratios vs first target ###"];
Do[
  dd = dot0;
  lv = Select[leadOf[dd], Norm[#] > 10^-10 &];
  r0 = lv[[1]];
  bad = 0;
  Do[
    r = lv[[k]];
    Do[
      If[Abs[r0[[i]]*r[[j]] - r0[[j]]*r[[i]]] > 10^-6*Abs[r0[[i]]*r[[j]]] + 10^-8, bad++],
      {i, 1, 8}, {j, i + 1, 8}],
    {k, 2, Length[lv]}];
  Print["  dot=", dd, ": 非共线配对 = ", bad, " / ", (Length[lv] - 1)*28],
  {dot0, {3, 4}}];

(* 共线方向数值 *)
Print["### [D] canonical leading direction (normalized) ###"];
Do[
  dd = dot0;
  lv = Select[leadOf[dd], Norm[#] > 10^-10 &];
  r0 = lv[[1]]/Norm[lv[[1]]];
  Print["  dot=", dd, "  leading dir = ", ToString[N[r0, 8], InputForm]];
  Print["    比例 r1:r5:r6 = ", N[r0[[1]]/r0[[5]]], " : ", N[r0[[1]]/r0[[6]]]],
  {dot0, {3, 4}}];

Print["DONE"];
