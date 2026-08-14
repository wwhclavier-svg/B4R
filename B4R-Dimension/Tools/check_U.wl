Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
rep = FPRepresentation[MakeTempTopo[{l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
        {l1, l2}, {p}, {p^2 -> s}]];
U = rep[[1]];
Print["FIDev U = ", U];
xvars = Cases[Variables[U], _Symbol[_Integer]];
Print["monomials: ", CoefficientRules[U, xvars]];
(* Baikov det-Gram U: det[[l1^2, l1.l2],[l1.l2, l2^2]] 用 z 变量 *)
z1 = l1sq - msq; z3 = l2sq - msq;
(* l1.l2 = (z5 - z2 - z4 + msq + s)/2,  z2 = (l1+p)^2, z4 = (l2+p)^2 *)
l1l2 = (z5v - z2v - z4v + msq + s)/2;
detG = (z1v + msq)(z3v + msq) - l1l2^2;
Print["Baikov det-Gram 的 z1z3 系数: ", Coefficient[detG, z1v z3v]];
Print["Baikov det-Gram 的 z2z4 系数: ", Coefficient[detG, z2v z4v]];
Print["Baikov det-Gram 的 z1z2 系数: ", Coefficient[detG, z1v z2v]];
