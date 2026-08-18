(* crosscheck_targets.wl — 独立重算两个目标自身的系数 *)
Get["Common.wl"];


myTargets = {"j"["SR212m3", 1, -2, 1, 0, 1], "j"["SR212m3", 1, -3, 1, 0, 1]};
pm = {"j"["SR212m3",1,0,1,0,0], "j"["SR212m3",1,0,1,0,1], "j"["SR212m3",1,-1,1,-1,1]};
res = BladeReduce[Topology["SR212m3", kin], myTargets, pm, "Numeric" -> kin];
freshRules = Association[res["Rules"]];
Print["fresh masters: ", res["Masters"]];
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"];
Do[
  fresh = Together[freshRules[t] /. $d -> d];
  old = Together[rulesA[t] /. $d -> d];
  Print[t, "  match? ", fresh === old];
  If[fresh =!= old,
    Print["  fresh: ", Factor[fresh]];
    Print["  v3:    ", Factor[old]]],
  {t, myTargets}];
Print["DONE"];
