(* TB123: explicit nabla-closure check.  A(s) in Q(s) (d=7), 87 coefficients.
   nabla c = d_s c + c . A (row convention). Verify support stays in 15-dim. *)
Get["/root/sr212_stage0/tb123_A.mx"];        (* {A, Ds, effM22} *)
Get["/root/sr212_stage0/tb123_coeffs_s.mx"];
A = A /. x_Symbol /; SymbolName[x] === "s" :> s;   (* Blade FIDev`s -> Global s *)

coeffs = summ[[All, 2]];
used15 = {1, 2, 3, 4, 7, 8, 10, 11, 12, 13, 14, 15, 16, 19, 21};
supp[cv_] := Select[Range[22], Together[cv[[#]]] =!= 0 &];

(* representative targets: corner, dot1, rank1, dot2-double, rank2 *)
repr = {1, 2, 8, 9, 10};
names = {"corner", "dot1", "rank1", "dot2-double", "rank2"};

Do[
  c = coeffs[[repr[[k]]]];
  dc = D[c, s];
  cA = Together[c . A];              (* the A-term of nabla *)
  nc = Together[dc + cA];            (* full nabla c *)
  Print["== ", names[[k]], " =="];
  Print["  supp(c) size: ", Length[supp[c]],
    "   supp(dc) outside 15: ", Complement[supp[dc], used15],
    "   supp(c.A) outside 15: ", Complement[supp[cA], used15],
    "   supp(nabla c) outside 15: ", Complement[supp[nc], used15]],
  {k, Length[repr]}];

(* full check over all 87: does nabla keep the 15-dim support? *)
bad = {};
Do[
  c = coeffs[[k]];
  nc = Together[D[c, s] + c . A];
  If[Complement[supp[nc], used15] =!= {}, AppendTo[bad, k]],
  {k, 87}];
Print["targets whose nabla c leaves the 15-dim support: ", bad, "  (of 87)"];
