(* 不等质量 sunrise (SR212): AMFlow 主积分 + 约化拼接, 验证抵消 *)
Off[General::shdw];
current = DirectoryName[$InputFileName];
$AMFlowRoot = AbsoluteFileName[FileNameJoin[{current, "..", "..", "amflow"}]];
Get[FileNameJoin[{$AMFlowRoot, "AMFlow.m"}]];
SetReductionOptions["IBPReducer" -> "Blade"];

AMFlowInfo["Family"] = sr212;
AMFlowInfo["Loop"] = {l1, l2};
AMFlowInfo["Leg"] = {p};
AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = {p^2 -> s};
AMFlowInfo["Propagator"] = {l1^2 - m1, (l1 + p)^2 - m2, l2^2 - m3, (l2 + p)^2 - m4, (l1 + l2 + p)^2 - m5};
AMFlowInfo["Numeric"] = {m1 -> 1, m2 -> 4, m3 -> 2, m4 -> 5, m5 -> 3, s -> 3/2};
AMFlowInfo["NThread"] = 4;

masters = {j[sr212,1,0,1,0,0], j[sr212,1,0,1,0,1], j[sr212,1,-1,1,-1,1]};

(* 约化系数 (不等质量, 数值 d 有理函数) *)
c1[d_] := (-3 (4 - 17 d + 9 d^2))/(d (-2 + 3 d));
c2[d_] := (3 (-454 + 319 d))/(4 (-2 + 3 d));
c3[d_] := (6 (-3 + 2 d))/(-2 + 3 d);

leadPower[ser_] := If[Head[ser] === SeriesData, ser[[4]]/ser[[6]], "?"];

probe[d0_, prec_, order_] := Module[{sol, m1, m2, m3, c1s, c2s, c3s, texpr, tser, lp},
  SetAMFOptions["D0" -> d0];
  sol = SolveIntegrals[masters, prec, order];
  m1 = j[sr212,1,0,1,0,0] /. sol;
  m2 = j[sr212,1,0,1,0,1] /. sol;
  m3 = j[sr212,1,-1,1,-1,1] /. sol;
  Print["\n===== D0 = ", d0, " ====="];
  Print["  M1 (tadpole m1*m3) = ", m1];
  Print["  M5 (sunrise corner) = ", m2];
  Print["  M6 (numerator sunrise) = ", m3];
  (* d = d0 - 2 eps; 系数代入 *)
  c1s = Series[c1[d0 - 2 eps], {eps, 0, order}];
  c2s = Series[c2[d0 - 2 eps], {eps, 0, order}];
  c3s = Series[c3[d0 - 2 eps], {eps, 0, order}];
  (* 拼接: 全部转表达式后相乘, 再取 eps 级数 *)
  texpr = Normal[c1s] * m1 + Normal[c2s] * m2 + Normal[c3s] * m3;
  tser = Series[texpr, {eps, 0, order}];
  lp = leadPower[tser];
  Print["  target j[1,-3,1,0,1] = ", tser];
  Print["    leading: eps^", lp];
  {d0, m1, m2, m3, tser}
];

results = {};
Do[AppendTo[results, probe[d0, 15, 3]], {d0, {2, 4/3, 2/3, 0, -2/3}}];
DumpSave["sr212_amflow_cancel2.mx", results];
Print["\nSaved sr212_amflow_cancel2.mx"];
Print["DONE"];
