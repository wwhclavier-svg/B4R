(* TB123: generate s-direction PF connection A(s), dJ/ds = A J.
   kinematics: s1=2, s2=4 fixed; d=7 (non-singular) fixed; s symbolic.
   pdlist/sprule taken verbatim from FIFam.wl TB123 entry. *)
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
Print["masters (first 3) = ", Take[masters, 3]];
Print["masters count = ", Length[masters]];

Print["--- GenerateDE (Blade backend), s1=2, s2=4 ---"];
res = GenerateDE[masters, s, "TB123", pdlist, loopmom, extmom, sprule,
  Method -> "Native", Modulus -> Prime[1000000]];
Print["AssociationQ: ", AssociationQ[res]];
If[AssociationQ[res] && KeyExistsQ[res, "DE_Matrix"],
  Araw = res["DE_Matrix"];
  Print["A dims: ", Dimensions[Araw]];
  Print["A[[1,1]] = ", Araw[[1, 1]]];
  Print["eps symbols present: ",
    DeleteDuplicates[Cases[Araw, _Symbol, Infinity] ~Join~
      Cases[Araw, eps, Infinity]]],
  Print["res head = ", Head[res], "  Short: ", Short[res, 3]]];
