(* inspect one coefficient *)
Get["/home/ykm/work-knowledge/Projects/FIDev/FIDev.wl"];
Get["../SR212m3/sr212_isp_rules.m"];
Print["masters = ", mast];
t1 = targets[[6]]; (* j[2,-1,1,0,1] *)
expr = rulesA[t1];
Print["target = ", t1];
Print["expr leafcount = ", LeafCount[expr]];
expr0 = expr /. {m1 -> 0, m2 -> 0, m3 -> 0, m4 -> 0, m5 -> 0, s -> 1};
Print["after masses=0, s=1 leafcount = ", LeafCount[expr0]];
Print["expr0 = ", expr0];
Print["masters in expr0: ", Cases[expr0, _j, Infinity] // Union];
Do[
  c = Together[Coefficient[expr0, m]];
  If[c =!= 0, Print[cleanName[m], " coeff: ", c, " den factors: ", FactorList[Denominator[c]]]],
  {m, mast}];
