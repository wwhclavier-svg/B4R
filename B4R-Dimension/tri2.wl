(* 修正推导: J = 2(-1)^{d/2-3} (2^{d/2-2}-1) Gamma[d/2-2] Gamma[d/2-1] / ((d/2-2) Gamma[d-3]) *)
Jana[d_] := 2 (2^(d/2 - 2) - 1) Gamma[d/2 - 2] Gamma[d/2 - 1]/((d/2 - 2) Gamma[d - 3]);
Jnum[d_] := 2 NIntegrate[(x2 (1 - x2 + x3))^(d/2 - 3), {x2, 0, 1}, {x3, 0, 1 - x2},
  WorkingPrecision -> 20, MaxRecursion -> 30];
Do[
  num = Jnum[d]; an = Jana[d];
  Print["d=", d, ": 数值=", N[num, 8], "  解析=", N[an, 8], "  ratio=", N[num/an, 10]],
  {d, {5, 6, 7, 8, 9/2, 11/2}}];
Print["--- 解析延拓关键点:"];
Print["  d=3:  ", N[Jana[3], 12], "  (1/Gamma(0)=0 -> 零点)"];
Print["  d=4:  ", Limit[Jana[4 + e], e -> 0], "  (2^{d/2-2}-1=0 抵消 Gamma(0)?)"];
Print["  d=2:  ", Limit[Jana[2 + e], e -> 0]];
