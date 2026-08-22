(* TB123 Stage A (CoefMod 口径): s-PF connection A(s), 87 coefficients c_nu(s),
   nabla = d_s + c.A (row), C_IBP saturation test.
   kinematics: s1=2, s2=4, d=7 fixed; s symbolic. *)
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

pdlist = {l1^2, (l1 - p1)^2, (l1 - p1 - p2)^2, (l2 + p1 + p2)^2,
          l2^2, (l1 + l2)^2, (l2 + p1)^2};
loopmom = {l1, l2};
extmom = {p1, p2};
sprule = {p1^2 -> s1, p2^2 -> s2, p1*p2 -> (s - s1 - s2)/2};

Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
masters = "j"["TB123", Sequence @@ nuOf[#]] & /@ effM22;

Print["--- GenerateDE (Blade, cached) ---"];
res = GenerateDE[masters, s, "TB123", pdlist, loopmom, extmom, sprule,
  Method -> "Blade", "BladeNumeric" -> {s1 -> 2, s2 -> 4}];
If[! (AssociationQ[res] && KeyExistsQ[res, "DE_Matrix"]),
  Print["FAILED: ", Short[res, 3]]; Quit[]];
Araw = res["DE_Matrix"];
Print["A dims = ", Dimensions[Araw]];

(* identify the dimension symbol used by Blade (eps or $d) and set d = 7 *)
syms = DeleteDuplicates[Cases[Araw, _Symbol, Infinity]];
Print["symbols in A: ", syms];
epsSym = SelectFirst[syms, ! FreeQ[{eps, $d, Eps, dD}, #] &, eps];
dFix = epsSym -> (4 - 7)/2;          (* 4 - 2 eps = d, d = 7 => eps = -3/2 *)
Print["dFix = ", dFix];

A = Together[Araw /. dFix];
Print["A[[1,1]] = ", A[[1, 1]]];
Print["A[[1,2]] = ", A[[1, 2]]];
Print["A[[2,1]] = ", A[[2, 1]]];

(* singular divisor D(s) from A denominators *)
denF = DeleteDuplicates[Flatten[
  Table[Select[FactorList[Denominator[Together[A[[i, j]]]]][[All, 1]],
    ! FreeQ[#, s] &], {i, 22}, {j, 22}]]];
Print["A singular factors: ", denF];
Ds = Times @@ denF;
Print["D(s) = ", Ds];

DumpSave["/root/sr212_stage0/tb123_A.mx", {A, Ds, effM22}];
Print["saved tb123_A.mx"];
