(* j[2,1,1], tri0, M1=1, M2=2, M3=0. F = -x2(1-x2+x3)
   完整公式: J = Gamma(4-d/2) (-1)^{d/2-4} Gamma(d/2-3) *
             [ A Gamma(d/2-2)/Gamma(d-5) - B Gamma(d/2-1)/Gamma(d-4) ]
   A = 2(2^{d/2-3}-1)/(d/2-3),  B = (2^{d/2-2}-1)/(d/2-2)          *)
A[d_] := 2 (2^(d/2 - 3) - 1)/(d/2 - 3);
Bf[d_] := (2^(d/2 - 2) - 1)/(d/2 - 2);
Jana[d_] := Gamma[4 - d/2] (-1)^(d/2 - 4) Gamma[d/2 - 3]
  (A[d] Gamma[d/2 - 2]/Gamma[d - 5] - Bf[d] Gamma[d/2 - 1]/Gamma[d - 4]);

(* 数值 (收敛区 d>6): J = Gamma(4-d/2)(-1)^{d/2-4} ∫(1-x2-x3)(x2(1-x2+x3))^{d/2-4} *)
Jnum[d_] := Gamma[4 - d/2] (-1)^(d/2 - 4) NIntegrate[
  (1 - x2 - x3) (x2 (1 - x2 + x3))^(d/2 - 4),
  {x2, 0, 1}, {x3, 0, 1 - x2}, WorkingPrecision -> 20, MaxRecursion -> 30];

Print["--- 收敛区数值 vs 解析 (ratio):"];
Do[
  num = Jnum[d]; an = Jana[d];
  Print["d=", d, ": 数值=", N[num, 8], "  解析=", N[an, 8], "  ratio=", N[num/an, 10]],
  {d, {7, 8, 9, 10}}];

Print["--- 极点结构 (解析延拓):"];
Print["  d=6:  J ~ ", N[Limit[(d - 6) Jana[d], d -> 6], 10], "/(d-6)   (一阶)"];
Print["  d=8:  J ~ ", N[Limit[(d - 8) Jana[d], d -> 8], 10], "/(d-8)   (一阶)"];
Print["  d=4:  J ~ ", N[Limit[(d - 4) Jana[d], d -> 4], 10], "/(d-4)   (一阶)"];
Print["  d=3:  J(3) = ", N[Jana[3], 10], "  (零点?)"];
Print["  d=5:  J(5) = ", N[Jana[5], 10]];
