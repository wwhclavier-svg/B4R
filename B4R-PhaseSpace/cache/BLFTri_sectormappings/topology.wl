If[KeyExistsQ["ParallelOptions"/.SystemOptions["ParallelOptions"],#],SetSystemOptions["ParallelOptions"->#->1]]&/@{"ParallelThreadNumber","MKLThreadNumber"};
SetDim[4 - 2*eps];
Internal = {k1};
External = {p1, p2};
MomentumConservation = {};
Replacements = {p1^2 -> s1, p1*p2 -> (-8 - s1)/2, p2^2 -> 8};
Propagators = {k1^2, (k1 - p1)^2, (k1 + p2)^2}/. MomentumConservation//Expand;
NewBasis[BLFTri,Propagators,Internal, External, MomentumConservation, Replacements,"ExtraIntDeriv"->{{{0}, {0}, {0}}}];
AnalyzeSectors[BLFTri,{1, 1, 1},"CutDs"->{0, 0, 0},"Prescription"->{1, 1, 1},"CloseSyms"->False,"ExtSyms"->True,"SubgraphSyms"->False];
