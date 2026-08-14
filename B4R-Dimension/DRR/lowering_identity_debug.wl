(* lowering_identity_debug.wl — 数值诊断: 完整 lowering 恒等式在 d=10^6 的逐项核对 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};

Get["../SR212m3/sr212m3_lowering_v2.mx"];
lmk = LM /. kinH;
Get["../SR212m3/sr212_3m_highdotrank_v2.mx"];   (* {hr, masters, targets, {}} *)

coeff[nu_List] := Table[Together[Coefficient[hr[j[fam, Sequence @@ nu]], m]], {m, masters}] /. kinH /. $d -> d;
pref[d_] := 4/((d - 2)*(d - 1)*s) /. kinH;
b0 = (-(msq/4))*(msq - s)^2 /. kinH;

D0 = 10.0^6;
nu0 = {4, 0, 1, -3, 1};
c8 = coeff[nu0];
lhs = (c8 /. d -> D0 + 2) . (lmk /. d -> D0);
Print["nu = ", nu0, "   ||lhs|| = ", Norm[lhs], "  (lhs ~ d^1?)"];

r0 = pref[D0]*b0*(c8 /. d -> D0);
Print["  ||lhs - pref b0 c|| = ", Norm[lhs - r0]];

ispTerms = {{{0, -2, 0, -1, 0}, -1/4}, {{0, -1, 0, -2, 0}, -1/4}, {{0, -1, 0, -1, 0}, (3 msq + s)/4 /. kinH}};
rhs = r0;
Do[
  sh = ispTerms[[k, 1]]; bc = ispTerms[[k, 2]];
  nup = nu0 + sh;
  If[!KeyExistsQ[hr, j[fam, Sequence @@ nup]], Print["  MISSING partner ", nup]; Continue[]];
  rhs = rhs + pref[D0]*bc*(coeff[nup] /. d -> D0);
  Print["  + b(", sh, ") partner ", nup, ":  ||lhs - rhs|| = ", Norm[lhs - rhs]],
  {k, Length[ispTerms]}];

(* 残差向量分量 *)
res = lhs - rhs;
Print["  residual vector: ", ToString[N[res, 4], InputForm]];
Print["  residual components nonzero at: ",
  Position[res, x_ /; Abs[x] > 10^-6*Norm[lhs]] // Flatten];

Print["DONE"];
