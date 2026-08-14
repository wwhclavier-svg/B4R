(* kappa_expansion_nullity.wl — v2: kappa-展开系数矩阵的零空间 (修正 Series 变量作用域) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};

Get["../SR212m3/sr212m3_drr8_v2.mx"];
Get["../SR212m3/sr212m3_lowering_v2.mx"];
cmk = CM /. kinH; lmk = LM /. kinH;

(* M(1/kap) = kap^-q (M0 + M1 kap + ...): 归一化 g(kap) = kap^q M(1/kap), 取 kap^expo 系数 *)
kapcoeff[M_, dim_, q_, expo_] := Module[{g, i, j, kap},
  g = Table[Series[(kap^q) (M[[i, j]] /. d -> 1/kap), {kap, 0, 8}] // Normal, {i, dim}, {j, dim}];
  Table[Coefficient[g[[i, j]], kap, expo], {i, dim}, {j, dim}]
];
nul[M_] := Length[NullSpace[N[M, 30]]];

Print["### SR212m3: R_k (R = d^2 (R0 + R1 kap + ...)) ###"];
Do[
  Mk = kapcoeff[cmk, 8, 2, kk];
  Print["  R_", kk, ":  nullity = ", nul[Mk],
    If[kk == 0, "   det = " <> ToString[Det[N[Mk, 20]]], ""]],
  {kk, 0, 4}];
Print["### SR212m3: L_k (L = d^-2 (L0 + L1 kap + ...)) ###"];
Do[
  Mk = kapcoeff[lmk, 8, -2, kk];
  Print["  L_", kk, ":  nullity = ", nul[Mk],
    If[kk == 0, "   det = " <> ToString[Det[N[Mk, 20]]], ""]],
  {kk, 0, 4}];

Print["### 增长向量 r 与 R_k 的作用 (R_k^T . r) ###"];
Get["../SR212m3/sr212_3m_highdotrank.mx"];
hr = rulesA; Clear[rulesA, mast, effM];
nu0 = {4, 0, 1, -3, 1};
c8 = Table[Together[Coefficient[hr[j[fam, Sequence @@ nu0]], m]], {m, masters}] /. kinH /. $d -> d;
r = Table[Limit[c8[[i]]/d^3, d -> Infinity], {i, 8}];
Print["  r = ", ToString[N[r, 8], InputForm]];
Do[
  Mk = kapcoeff[cmk, 8, 2, kk];
  act = N[Transpose[Mk], 30] . N[r, 30];
  Print["  R_", kk, "^T . r : max|.| = ", Max[Abs[act]]],
  {kk, 0, 4}];

Print["### TRI (7x7, q=1): R_k ###"];
Get["../TRI/tri_drr_close.mx"];
n7 = Length[Cd];
Do[
  Mk = kapcoeff[Cd, n7, 1, kk];
  Print["  TRI R_", kk, ":  nullity = ", nul[Mk],
    If[kk == 0, "   det = " <> ToString[Det[N[Mk, 20]]], ""]],
  {kk, 0, 3}];

Print["DONE"];
