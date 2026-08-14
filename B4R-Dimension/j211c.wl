(* 修正: J = Gamma(4-d/2)(-1)^{d/2-4}[C-D] B(d/2-3, d/2-1)
   C = 2(2^{d/2-3}-1)/(d/2-3),  D = (2^{d/2-2}-1)/(d/2-2)
   B(a,b) = Gamma[a]Gamma[b]/Gamma[a+b]                      *)
C1[d_] := 2 (2^(d/2 - 3) - 1)/(d/2 - 3);
D1[d_] := (2^(d/2 - 2) - 1)/(d/2 - 2);
Jana[d_] := Gamma[4 - d/2] (-1)^(d/2 - 4) (C1[d] - D1[d])
  Gamma[d/2 - 3] Gamma[d/2 - 1]/Gamma[d - 4];

Jnum[d_] := Gamma[4 - d/2] (-1)^(d/2 - 4) NIntegrate[
  (1 - x2 - x3) (x2 (1 - x2 + x3))^(d/2 - 4),
  {x2, 0, 1}, {x3, 0, 1 - x2}, WorkingPrecision -> 20, MaxRecursion -> 30];

Print["--- 数值 vs 解析 (收敛区 d>6):"];
Do[
  num = Jnum[d]; an = Jana[d];
  Print["d=", d, ": 数值=", N[num, 8], "  解析=", N[an, 8], "  ratio=", N[num/an, 10]],
  {d, {7, 8, 9, 21/2}}];

Print["--- 关键点 (Limit, 含相位提取):"];
Do[
  Print["  d=", d0, ":  J = ", Limit[Jana[d0 + e], e -> 0],
    "  留数 = ", Limit[(d - d0) Jana[d], d -> d0]],
  {d0, {2, 3, 4, 6, 8}}];
