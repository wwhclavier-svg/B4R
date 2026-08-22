(* TB123: does d_s keep the 15-dim coefficient subspace invariant?
   (nabla = d_s + c.A; the d_s part alone, before the A-term) *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];
coeffs = summ[[All, 2]];
dcoeffs = Together[D[#, s] & /@ coeffs];

(* union rank of {c_nu} u {d_s c_nu} at generic points *)
pts = {7, 9, 11, 13};
all = Join[coeffs, dcoeffs];
rUnion = Max[Table[MatrixRank[N[all /. s -> p, 50]], {p, pts}]];
Print["rank of {c, d_s c} union = ", rUnion, "  (c alone = 15)"];

(* does d_s map the 15-dim span back into it?  check: d_s c_nu in span{c} *)
(* numeric: project d_s c onto the span of c at a generic point *)
p = 7;
Vc = N[coeffs /. s -> p, 50];
Vd = N[dcoeffs /. s -> p, 50];
{base, indep} = RowReduce[Vc];
Print["field rank at s=7: ", Length[indep]];
(* residual of d_s c after projecting onto span(c): use QR / least squares *)
resid = Table[
  Module[{A = base, b = Vd[[k]]},
    Norm[b - A . (PseudoInverse[A] . b)]],
  {k, Length[Vd]}];
Print["max residual of d_s c in span(c): ", Max[resid]];
Print["all residuals ~ 0: ", Max[resid] < 10^-20];
