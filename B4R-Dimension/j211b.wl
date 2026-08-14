A[d_] := 2 (2^(d/2 - 3) - 1)/(d/2 - 3);
Bf[d_] := (2^(d/2 - 2) - 1)/(d/2 - 2);
Jana[d_] := Gamma[4 - d/2] (-1)^(d/2 - 4) Gamma[d/2 - 3]
  (A[d] Gamma[d/2 - 2]/Gamma[d - 5] - Bf[d] Gamma[d/2 - 1]/Gamma[d - 4]);

Print["--- Limit 精确值:"];
Do[
  Print["  d=", d0, ": J = ", Limit[Jana[d0 + e], e -> 0]],
  {d0, {3, 5, 7, 9, 11}}];
Print["--- 极点留数:"];
Do[
  Print["  d=", d0, ": Res = ", Limit[(d - d0) Jana[d], d -> d0]],
  {d0, {2, 4, 6, 8}}];
Print["--- d=7 数值核对:"];
Jnum[d_] := Gamma[4 - d/2] (-1)^(d/2 - 4) NIntegrate[
  (1 - x2 - x3) (x2 (1 - x2 + x3))^(d/2 - 4),
  {x2, 0, 1}, {x3, 0, 1 - x2}, WorkingPrecision -> 20, MaxRecursion -> 30];
Print["  数值(7) = ", N[Jnum[7], 10], "  解析(7) = ", N[Jana[7], 10]];
