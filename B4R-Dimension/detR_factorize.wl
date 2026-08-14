Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["/home/ykm/work-knowledge/Projects/B4R/B4R-Dimension/sr212_3m_drr8.mx"];

(* normalize symbol names: d, msq, s *)
norm = {x_Symbol /; SymbolName[x] === "d" :> d,
        x_Symbol /; SymbolName[x] === "msq" :> msq,
        x_Symbol /; SymbolName[x] === "s" :> s};
cm = CM /. norm;
Print["matrix dim: ", Dimensions[cm]];

(* substitute generic kinematics, keep d symbolic; avoid thresholds msq=s, 9msq=s *)
kin1 = {msq -> 7/3, s -> 11/5};
kin2 = {msq -> 5/2, s -> 3};

detAt[k_] := Module[{m = cm /. k},
  Print["  computing det at ", k, " ..."];
  Together[Det[Map[Together, m, {2}]]]];

Do[
  t0 = AbsoluteTime[];
  dt = detAt[k];
  Print["det at ", k, " (", Round[AbsoluteTime[] - t0], " s):"];
  Print["  numerator factors:   ", Factor[Numerator[dt]]];
  Print["  denominator factors: ", Factor[Denominator[dt]]],
  {k, {kin1, kin2}}];
Print["DONE"];
