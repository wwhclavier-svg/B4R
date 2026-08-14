(* VerifySR212Blade.wl — 数值验证 Blade 的 SR212 顶角约化规则 (2026-08-11, v3)
   Blade: j[1,1,1,1,1] = (4-18eps+18eps^2)/(eps^2 s^2) j[1,0,1,0,1]
                       + (1-2eps)/(eps s) j[1,1,1,1,0]
   FP 数值积分, s=-1 (欧氏), eps=2/5 (d=3.2, 收敛域内)。
*)
Get["/home/ykm/work-knowledge/Projects/FIDev/FIDev.wl"];
RegisterAllFamilies[];
top = Topology["SR212", {}];
{U0, F0} = FPRepresentation[top];
xx = FIDev`FIRep`Private`x;
toZ = Table[xx[i] -> Symbol["z" <> ToString[i]], {i, 5}];
{z1, z2, z3, z4, z5} = Table[Symbol["z" <> ToString[i]], {i, 5}];

eps = 2/5; d = 4 - 2 eps;

UU = U0;
FF = -(F0 /. {m1 -> 0, m2 -> 0, m3 -> 0, m4 -> 0, m5 -> 0} /. s -> -1);
Print["U = ", UU];
Print["Fp = ", FF];

(* Blade 系数 *)
Acoeff = (4 - 18 eps + 18 eps^2)/(eps^2 * 1);
Bcoeff = (1 - 2 eps)/(eps * (-1));
Print["A = ", Acoeff, ", B = ", Bcoeff];

(* 被积函数: intRaw[ν] = U^a F^b  with a = N-(L+1)d/2, b = -(N-Ld/2) *)
(* prefactor p[ν] = (-1)^N Gamma[N-Ld/2] / Prod Gamma[ν_a] *)
(* top: N=5, pTop = -Gamma[5-d] = -Gamma[1+2eps] *)
(* sun: N=3, pSun = -Gamma[3-d] = -Gamma[-1+2eps] *)
(* db:  N=4, pDb  = Gamma[4-d] = Gamma[2eps] *)

(* --- sunset j[1,0,1,0,1]: 2-simplex --- *)
fSun = ((UU^(-3+3 eps))(FF^(1-2 eps)) /. toZ) /. {z2 -> 0, z4 -> 0, z5 -> 1 - z1 - z3};
jsun = -Gamma[-1+2 eps] NIntegrate[fSun, {z1, 0, 1}, {z3, 0, 1 - z1},
    WorkingPrecision -> 20, PrecisionGoal -> 10, MaxRecursion -> 30];
Print["j[1,0,1,0,1] = ", jsun];

(* --- double-bubble j[1,1,1,1,0]: 3-simplex --- *)
fDb = ((UU^(-2+3 eps))(FF^(-2 eps)) /. toZ) /. {z5 -> 0, z4 -> 1 - z1 - z2 - z3};
jdb = Gamma[2 eps] NIntegrate[fDb, {z1, 0, 1}, {z2, 0, 1 - z1}, {z3, 0, 1 - z1 - z2},
    WorkingPrecision -> 20, PrecisionGoal -> 10, MaxRecursion -> 30];
Print["j[1,1,1,1,0] = ", jdb];

rhs = Acoeff jsun + Bcoeff jdb;
Print["RHS(Blade) = ", rhs];

(* --- 顶角 j[1,1,1,1,1]: 4-simplex, GlobalAdaptive + SingularityDepth --- *)
fTop = ((UU^(-1+3 eps))(FF^(-1-2 eps)) /. toZ) /. {z5 -> 1 - z1 - z2 - z3 - z4};
jtop = -Gamma[1+2 eps] NIntegrate[fTop,
    {z1, 0, 1}, {z2, 0, 1 - z1}, {z3, 0, 1 - z1 - z2}, {z4, 0, 1 - z1 - z2 - z3},
    Method -> {"GlobalAdaptive", "MaxErrorIncreases" -> 100000,
               "SingularityDepth" -> 8},
    WorkingPrecision -> 20, PrecisionGoal -> 6, AccuracyGoal -> 8,
    MaxRecursion -> 50];
Print["j[1,1,1,1,1] = ", jtop];
Print["ratio LHS/RHS = ", jtop/rhs];

(* 解析对照 *)
G11 = Gamma[eps] Gamma[1 - eps]^2/Gamma[2 - 2 eps];
Print["j_db analytic = G(1,1)^2 = ", N[G11^2, 15]];
Print["[DONE]"];
