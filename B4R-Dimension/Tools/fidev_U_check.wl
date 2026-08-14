(* fidev_U_check.wl — 实测 FIDev 对 SR212m3 pdlist 的 U 多项式 *)
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

pd = {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq};
lm = {l1, l2}; em = {p}; rep = {p^2 -> s};

{U, F} = FIDev`FIRep`FPRepresentation[pd, lm, em, rep];
Uex = Expand[U];
Print["FIDev U = ", Uex];

(* 正确 U = det M, M = [[x1+x2+x5, x5],[x5, x3+x4+x5]] *)
xh = FIDev`FIRep`Private`x;
M = {{xh[1] + xh[2] + xh[5], xh[5]}, {xh[5], xh[3] + xh[4] + xh[5]}};
Uref = Expand[Det[M]];
Print["ref   U = ", Uref];
Print["MATCH: ", Uex === Uref];

(* 也测 SymanzikMonomials (DRR 路径) *)
mons = FIDev`FIDRR`SymanzikMonomials[pd, lm, em, rep];
Print["monomials = ", mons];
Print["DONE"];
