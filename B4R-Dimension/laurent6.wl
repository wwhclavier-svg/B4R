(* j111/j110 解析公式 (M1=1, M2=2, M3=0), 数值验证 *)
J111ana[d_] := Gamma[3 - d/2] (-1)^(d/2 - 3) (2^(d/2 - 2) - 1)/(d/2 - 2)
  Gamma[d/2 - 2] Gamma[d/2 - 1]/Gamma[d - 3];
J111num[d_] := Gamma[3 - d/2] (-1)^(d/2 - 3) NIntegrate[
  x2^(d/2 - 3) (1 - x2 + x3)^(d/2 - 3), {x2, 0, 1}, {x3, 0, 1 - x2},
  WorkingPrecision -> 20, MaxRecursion -> 30];
J110ana[d_] := Gamma[2 - d/2] Gamma[d/2 - 1]^2/Gamma[d - 2];
J110num[d_] := Gamma[2 - d/2] NIntegrate[
  (x2 (1 - x2))^(d/2 - 2), {x2, 0, 1}, WorkingPrecision -> 20, MaxRecursion -> 30];

Print["--- 公式验证 (d=5,7):"];
Do[
  Print["j111 d=", d, ": 数值=", N[J111num[d], 8], "  解析=", N[J111ana[d], 8],
    "  ratio=", N[J111num[d]/J111ana[d], 10]],
  {d, {5, 7}}];
Do[
  Print["j110 d=", d, ": 数值=", N[J110num[d], 8], "  解析=", N[J110ana[d], 8],
    "  ratio=", N[J110num[d]/J110ana[d], 10]],
  {d, {5, 7}}];

Print["\n--- d=6 附近 Laurent (e = (6-d)/2, d = 6-2e):"];
e = e;
s111 = Series[Gamma[3 - (6 - 2 e)/2] (-1)^((6 - 2 e)/2 - 3) (2^((6 - 2 e)/2 - 2) - 1)/((6 - 2 e)/2 - 2)
   Gamma[(6 - 2 e)/2 - 2] Gamma[(6 - 2 e)/2 - 1]/Gamma[(6 - 2 e) - 3], {e, 0, 2}];
s110 = Series[Gamma[2 - (6 - 2 e)/2] Gamma[(6 - 2 e)/2 - 1]^2/Gamma[(6 - 2 e) - 2], {e, 0, 2}];
Print["  j111(6-2e) = ", s111];
Print["  j110(6-2e) = ", s110];

(* Blade 精确约化系数 (tri0, M1=1,M2=2,M3=0) *)
c111[d_] := -2 (d - 4)/(d - 6);
c110[d_] := -2 (d - 3) (d - 4)/(d - 6);
Print["  c111(6-2e) = ", Series[c111[6 - 2 e], {e, 0, 2}]];
Print["  c110(6-2e) = ", Series[c110[6 - 2 e], {e, 0, 2}]];

(* 组合: j211 = c111 j111 + c110 j110 *)
combo = c111[6 - 2 e] s111 + c110[6 - 2 e] s110;
Print["\n  j211(6-2e) = c111 j111 + c110 j110 = ", Simplify[Normal[Series[combo, {e, 0, 1}] + O[e]^2]]];
Print["  eps^-2 系数: ", Coefficient[Series[combo, {e, 0, 2}], e, -2], "  (应=0, 相消)"];
Print["  eps^-1 系数: ", N[Coefficient[Series[combo, {e, 0, 2}], e, -1], 12]];
