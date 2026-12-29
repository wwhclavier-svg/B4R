(* TB123: support-level check that d_s c_nu stays in the 15-coordinate subspace *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];
coeffs = summ[[All, 2]];
dcoeffs = Together[D[#, s] & /@ coeffs];

used15 = {1, 2, 3, 4, 7, 8, 10, 11, 12, 13, 14, 15, 16, 19, 21};
supp[cv_] := Select[Range[22], Together[cv[[#]]] =!= 0 &];

(* support of d_s c: any coordinate outside the 15? *)
outside = DeleteDuplicates[Flatten[
  Table[Complement[supp[dcoeffs[[k]]], used15], {k, Length[dcoeffs]}]]];
Print["d_s c supports outside 15-dim: ", outside, "  (empty = stays inside)"];

(* also support of products c*s^m? sanity on pole growth *)
Print["d_s c support sizes: min ", Min[Length /@ (supp /@ dcoeffs)],
  "  max ", Max[Length /@ (supp /@ dcoeffs)]];

(* union rank again, symbolic-safe numeric *)
pts = {7, 9, 11, 13};
Print["union rank {c, d_s c}: ",
  Max[Table[MatrixRank[N[Join[coeffs, dcoeffs] /. s -> p, 50]], {p, pts}]]];

(* check: every d_s c is a Q(s)-combination of the 15-dim basis? numeric projection *)
p = 7;
V = N[coeffs /. s -> p, 50];
Vd = N[dcoeffs /. s -> p, 50];
selIdx = Select[Range[87], MatrixRank[V[[;; #]]] == Length[Select[Range[#], MatrixRank[V[[;; #]]] == MatrixRank[V[[;; # - 1]]] + 1 &]] &];
(* simpler: pick 15 independent rows numerically *)
ind = {};
Do[
  If[MatrixRank[Join[V[[ind]], {V[[k]]}]] == Length[ind] + 1, AppendTo[ind, k]],
  {k, 87}];
Print["independent rows among c: ", Length[ind]];
B = V[[ind]];
proj = Table[Norm[Vd[[k]] - B . (PseudoInverse[B] . Vd[[k]])], {k, 87}];
Print["max |d_s c - proj_{span c}| = ", Max[proj],
  "  (should be ~0 if d_s c in span c)"];
