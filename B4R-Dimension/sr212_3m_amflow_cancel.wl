(* SR212m3 sunrise: AMFlow 主积分展开 + 约化关系拼接, 验证抵消 *)
Off[General::shdw];
current = DirectoryName[$InputFileName];
$AMFlowRoot = AbsoluteFileName[FileNameJoin[{current, "..", "..", "amflow"}]];
Get[FileNameJoin[{$AMFlowRoot, "AMFlow.m"}]];
SetReductionOptions["IBPReducer" -> "Blade"];

(* sunrise 族 *)
AMFlowInfo["Family"] = sr212m3;
AMFlowInfo["Loop"] = {l1, l2};
AMFlowInfo["Leg"] = {p};
AMFlowInfo["Conservation"] = {};
AMFlowInfo["Replacement"] = {p^2 -> s};
AMFlowInfo["Propagator"] = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};
AMFlowInfo["Numeric"] = {msq -> 1, s -> 3/2};
AMFlowInfo["NThread"] = 4;

masters = {j[sr212m3,1,0,1,0,0], j[sr212m3,1,0,1,0,1], j[sr212m3,1,-1,1,-1,1]};

(* 约化系数 (符号, d = D0 - 2 eps) *)
c1[d_] := (-8 msq^2 - 16 msq s - 26 msq^2 d - 12 msq s d - 6 s^2 d + 69 msq^2 d^2 + 52 msq s d^2 + 11 s^2 d^2)/(d (-2 + 3 d)) /. {msq->1, s->3/2};
c2[d_] := (-42 msq^3 - 78 msq^2 s - 6 msq s^2 - 2 s^3 + 81 msq^3 d + 81 msq^2 s d + 27 msq s^2 d + 3 s^3 d)/(3 (-2 + 3 d)) /. {msq->1, s->3/2};
c3[d_] := (-4 (3 msq + s) (-1 + 2 d))/(-2 + 3 d) /. {msq->1, s->3/2};

probe[d0_, prec_, order_] := Module[{sol, m1, m2, m3, target, lead},
  SetAMFOptions["D0" -> d0];
  sol = SolveIntegrals[masters, prec, order];
  m1 = j[sr212m3,1,0,1,0,0] /. sol;
  m2 = j[sr212m3,1,0,1,0,1] /. sol;
  m3 = j[sr212m3,1,-1,1,-1,1] /. sol;
  Print["\n===== D0 = ", d0, " ====="];
  Print["  M1 (tadpole^2) = ", m1];
  Print["  M5 (sunrise corner) = ", m2];
  Print["  M6 (numerator sunrise) = ", m3];
  (* 拼接 target = c1*M1 + c2*M5 + c3*M6, 代入 d = D0 - 2 eps *)
  target = Series[Normal[Series[c1[d0 - 2 e], {e, 0, order}]] * m1
                + Normal[Series[c2[d0 - 2 e], {e, 0, order}]] * m2
                + Normal[Series[c3[d0 - 2 e], {e, 0, order}]] * m3, {e, 0, order}];
  Print["  target j[1,-3,1,0,1] = ", target];
  If[Head[target] === SeriesData,
    lead = target[[4]]/target[[6]];
    Print["    leading: eps^", lead, "  (d0 - 2 eps 展开)"],
    Print["    (non-series)"]
  ];
  {d0, m1, m2, m3, target}
];

results = {};
Do[AppendTo[results, probe[d0, 15, 3]], {d0, {2, 4/3, 2/3, 0, -2/3}}];
DumpSave["sr212_3m_amflow_cancel.mx", results];
Print["\nSaved sr212_3m_amflow_cancel.mx"];
Print["DONE"];
