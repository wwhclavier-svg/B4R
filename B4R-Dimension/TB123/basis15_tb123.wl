(* TB123: construct an explicit Q(s)-basis of the 15-dim coefficient subspace.
   Also verify the ISP pattern of used vs unused coordinates. *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];

coeffs = summ[[All, 2]];
nuOf[m_] := Replace[m, FIDev`FIIBP`j[_, b__] :> {b}];
nu7 = nuOf[#][[7]] & /@ effM22;
Print["nu7 of all 22 effMasters: ", nu7];
used = Select[Range[22], MemberQ[Flatten[
   Table[Select[Range[22], Together[coeffs[[k, #]]] =!= 0 &], {k, Length[summ]}]], #] &];
Print["used coords nu7: ", nu7[[used]], "  (all <= 0: ",
  AllTrue[nu7[[used]], # <= 0 &], ")"];

(* numeric pivoting over s to find 15 independent vectors *)
sel = {}; V0 = {};
Do[
  cand = N[coeffs[[k]] /. s -> 7, 50];
  If[Length[sel] < 15 && MatrixRank[Join[V0, {cand}]] == Length[sel] + 1,
    AppendTo[sel, k]; AppendTo[V0, cand]],
  {k, Length[coeffs]}];
Print["independent subset size = ", Length[sel]];
Print["selected target indices: ", sel];

(* symbolic basis vectors *)
basis = coeffs[[sel]];
(* verify symbolic rank = 15 at a second point *)
Print["symbolic rank check (s->7, s->9): ",
  MatrixRank[basis /. s -> 7], ", ", MatrixRank[basis /. s -> 9]];

DumpSave["/root/sr212_stage0/tb123_basis15.mx", {basis, sel, summ[[All, 1]]}];
Print["saved tb123_basis15.mx"];
