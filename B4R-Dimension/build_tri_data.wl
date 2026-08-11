(* build_tri_data.wl — triEqual 数值数据生成 (m=1, M1=M2=M3=1), 输出 /tmp/tri_data.mx *)
(* 积分 (1/(i pi^{d/2}) 归一化, 亚阈值 -> 实数):
   tri(d)    = -Gamma(3-d/2) Int Int br^{d/2-3}        ((-1)^3 Wick 因子)
   tri121(d) = +Gamma(4-d/2) Int Int x br^{d/2-4}      (对称 -> 权重无关)
   bub(d)    = +Gamma(2-d/2) Int [1-x(1-x)]^{d/2-2}
   tad(d)    = -Gamma(1-d/2) *)
ClearAll[tad, bub, tri, tri121];
tad[d_] := -Gamma[1 - d/2];
bub[d_] := Gamma[2 - d/2] * NIntegrate[(1 - x (1 - x))^(d/2 - 2), {x, 0, 1}, WorkingPrecision -> 20];
br[x_, y_] := 1 - x (1 - x - y) - y (1 - x - y) - x y;
tri[d_] := -Gamma[3 - d/2] * NIntegrate[br[x, y]^(d/2 - 3),
    {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 20];
tri121[d_] := Gamma[4 - d/2] * NIntegrate[x * br[x, y]^(d/2 - 4),
    {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 20];

data = <||>;
Print["--- identity: tri121 == (d-4)/4 Tri + (3-d)/6 Bub + (d-2)/12 Tad (Blade 真解) ---"];
Do[
  lhs = tri121[d];
  rhs = (d - 4)/4 tri[d] + (3 - d)/6 bub[d] + (d - 2)/12 tad[d];
  data[{"identity", d}] = {lhs, rhs, Abs[(lhs - rhs)/lhs]};
  Print["  d=", d, ": rel = ", N[Abs[(lhs - rhs)/lhs], 3]],
  {d, {5, 7, 9}}];

Print["--- 8 求值点 ---"];
pts = {5, 7, 9, 11, 13, 15, 17, 19};
Do[
  data[{"tri", d}] = N[tri[d], 20];
  data[{"bub", d}] = N[bub[d], 20];
  data[{"tad", d}] = N[tad[d], 20];
  data[{"tri121", d}] = N[tri121[d], 20];
  Print["  d=", d, ": tri=", N[tri[d], 10], " bub=", N[bub[d], 10], " tad=", N[tad[d], 10], " tri121=", N[tri121[d], 10]],
  {d, pts}];

Print["--- Laurent: tri at d*=4 (log moments of bracket^-1) ---"];
Lk[k_] := NIntegrate[Log[br[x, y]]^k / br[x, y],
    {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 20];
Lkv = Table[Lk[k], {k, 0, 3}];
tri4c = Table[Sum[N[SeriesCoefficient[Gamma[1 + e], {e, 0, m - k}]] * (-1)^k/k! * Lkv[[k + 1]],
    {k, 0, m}], {m, 0, 3}];
data["tri4c"] = tri4c;
Print["  tri4c = ", N[tri4c, 10]];

Print["--- Laurent: tri at d*=2 (log moments of bracket^-2) ---"];
Lk2[k_] := NIntegrate[Log[br[x, y]]^k / br[x, y]^2,
    {x, 0, 1}, {y, 0, 1 - x}, WorkingPrecision -> 20];
Lk2v = Table[Lk2[k], {k, 0, 3}];
tri2c = Table[Sum[N[SeriesCoefficient[Gamma[2 + e], {e, 0, m - k}]] * (-1)^k/k! * Lk2v[[k + 1]],
    {k, 0, m}], {m, 0, 3}];
data["tri2c"] = tri2c;
Print["  tri2c = ", N[tri2c, 10]];

Print["--- Laurent: bub (1D, 同 bubEqual) ---"];
g = EulerGamma;
Mk1 = NIntegrate[Log[1 - x + x^2], {x, 0, 1}, WorkingPrecision -> 20];
Mk2 = NIntegrate[Log[1 - x + x^2]^2, {x, 0, 1}, WorkingPrecision -> 20];
bub4c = {1.0, -(g + Mk1), (g^2/2 + Pi^2/12) + g*Mk1 + Mk2/2};
Nk0 = NIntegrate[1/(1 - x + x^2), {x, 0, 1}, WorkingPrecision -> 20];
Nk1 = NIntegrate[Log[1 - x + x^2]/(1 - x + x^2), {x, 0, 1}, WorkingPrecision -> 20];
bub2c = {Nk0, -Nk1 - g*Nk0};
data["bub4c"] = bub4c; data["bub2c"] = bub2c;
Print["  bub4c = ", N[bub4c, 10], "  bub2c = ", N[bub2c, 10]];

Print["--- Laurent: tad (解析) ---"];
tad4c = {N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, -1]],
         N[Coefficient[Series[-Gamma[-1 + e], {e, 0, 2}], e, 0]]};
tad2c = {N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, -1]],
         N[Coefficient[Series[-Gamma[e], {e, 0, 2}], e, 0]]};
data["tad4c"] = tad4c; data["tad2c"] = tad2c;
Print["  tad4c = ", tad4c, "  tad2c = ", tad2c];

DumpSave["/tmp/tri_data.mx", data];
Print["saved /tmp/tri_data.mx"];
Quit[0];
