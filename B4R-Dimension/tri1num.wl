(* j[1,1,1] 无质量三角, M1=1, M2=2, M3=0. F = -x2(1-x2+x3) *)
(* 参数积分: J = 2(-1)^{d/2-3} ∫ dx2 dx3 (x2(1-x2+x3))^{d/2-3}, d>4 *)
Jnum[d_] := 2 NIntegrate[(x2 (1 - x2 + x3))^(d/2 - 3), {x2, 0, 1}, {x3, 0, 1 - x2},
  WorkingPrecision -> 20, MaxRecursion -> 30];
Jana[d_] := 2 (-1)^(d/2 - 3) (2^(d/2 - 2)/(d/2 - 2)^2
             - Gamma[d/2 - 2] Gamma[d/2 - 1]/((d/2 - 2) Gamma[d - 3]));
Do[
  num = Jnum[d] (-1)^(d/2 - 3);
  an = Jana[d] (-1)^(d/2 - 3);   (* 提取相位后的数值 *)
  Print["d=", d, ": 数值=", N[num, 10], "  解析=", N[an, 10], "  ratio=", N[num/an, 12]],
  {d, {5, 6, 7, 8}}];
Print["--- 解析延拓 d=3 (一般运动学):"];
Print["  J(3) = ", N[Jana[3], 12]];
Print["--- 等模退化对照 (F=-x2(1-x2), 纯 B 函数):"];
Jdeg[d_] := 2 (-1)^(d/2 - 3) Gamma[d/2 - 2] Gamma[d/2 - 1]/Gamma[d - 3];
Print["  Jdeg(3) = ", N[Jdeg[3], 12], "  (1/Gamma(0) = 0 -> 零点)"];
