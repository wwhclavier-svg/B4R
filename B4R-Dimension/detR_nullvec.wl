Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/sr212_3m_drr8.mx"];

norm = {x_Symbol /; SymbolName[x] === "d" :> d,
        x_Symbol /; SymbolName[x] === "msq" :> msq,
        x_Symbol /; SymbolName[x] === "s" :> s};
cm = CM /. norm;

(* patch tadpole^2 row: M1(d-2) = (d-2)^2/(4 msq^2) M1(d) *)
cm[[1]] = UnitVector[8, 1] (d-2)^2/(4 msq^2);

kin = {msq -> 7/3, s -> 11/5};
Do[
  R0 = cm /. kin /. d -> dstar;
  nul = NullSpace[Transpose[R0]];   (* left nullvectors w: w.R = 0 *)
  Print["d* = ", dstar, "  nullity = ", Length[nul]];
  Do[
    supp = Flatten[Position[w, x_ /; x =!= 0, {1}]];
    (* support via row-echelon: which columns are non-pivot *)
    Print["   w = ", w];
    Print["   supp(w) = ", supp],
    {w, nul}];
  Print["   pivot-free components (union of supports): ",
        Union @@ (Flatten[Position[#, x_ /; x =!= 0, {1}]] & /@
                  RowReduce[PadRight[nul, {Max[1, Length[nul]], 8}]] /. {} -> {{}})],
  {dstar, {2, 4/3, 8/3}}];
Print["DONE"];
