Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/sr212_3m_drr8.mx"];

norm = {x_Symbol /; SymbolName[x] === "d" :> d,
        x_Symbol /; SymbolName[x] === "msq" :> msq,
        x_Symbol /; SymbolName[x] === "s" :> s};
cm = CM /. norm;

Print["row 1: ", cm[[1]]];
Print["col 1 nonzero entries: ", Table[{i, cm[[i,1]] =!= 0}, {i, 8}]];

(* tadpole^2 row is a computation artifact (raising shift produced no targets).
   Factorized tadpole DRR: M1(d-2) = (d-2)^2/(4 msq^2) M1(d)  => contributes (d-2)^2.
   The nontrivial factor is the (2..8)x(2..8) minor. *)
minor = cm[[2;;8, 2;;8]];

kin = {{msq -> 7/3, s -> 11/5}, {msq -> 5/2, s -> 3}};
Do[
  t0 = AbsoluteTime[];
  dt = Together[Det[Map[Together, minor /. k, {2}]]];
  Print["minor det at ", k, " (", Round[AbsoluteTime[] - t0], " s):"];
  Print["  num: ", Factor[Numerator[dt]]];
  Print["  den: ", Factor[Denominator[dt]]];
  (* membership test for observed target poles {0, 2/3} mod 2Z *)
  Print["  det(d=0)=0? ", Together[dt /. d -> 0] === 0,
        "   det(d=2/3)=0? ", Together[dt /. d -> 2/3] === 0,
        "   det(d=8/3)=0? ", Together[dt /. d -> 8/3] === 0,
        "   det(d=-4/3)=0? ", Together[dt /. d -> -4/3] === 0],
  {k, kin}];
Print["DONE"];
