d = 5;
J111ana := Gamma[3 - d/2] (-1)^(d/2 - 3) (2^(d/2 - 2) - 1)/(d/2 - 2)
  Gamma[d/2 - 2] Gamma[d/2 - 1]/Gamma[d - 3];
Print["Gamma[3-d/2] = ", Gamma[3 - d/2]];
Print["(-1)^(d/2-3) = ", (-1)^(d/2 - 3)];
Print["(2^(d/2-2)-1)/(d/2-2) = ", (2^(d/2 - 2) - 1)/(d/2 - 2)];
Print["Gamma[d/2-2] = ", Gamma[d/2 - 2], "  Gamma[d/2-1] = ", Gamma[d/2 - 1], "  Gamma[d-3] = ", Gamma[d - 3]];
Print["Jana = ", N[J111ana, 12]];
Jnum := Gamma[3 - d/2] (-1)^(d/2 - 3) NIntegrate[
  x2^(d/2 - 3) (1 - x2 + x3)^(d/2 - 3), {x2, 0, 1}, {x3, 0, 1 - x2},
  WorkingPrecision -> 20, MaxRecursion -> 30];
Print["Jnum = ", N[Jnum, 12]];
Print["ratio = ", N[Jnum/J111ana, 12]];
