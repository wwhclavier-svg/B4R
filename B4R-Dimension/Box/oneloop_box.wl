Get["Common.wl"];
RegisterAllFamilies[];
normD = {x_Symbol /; SymbolName[x] === "d" :> d};

top = Topology["BOX", kin];
corners = Select[Tuples[{0, 1}, 4], Total[#] >= 1 &];
targs = "j"["BOX", Sequence @@ #] & /@ corners;
res = TimeConstrained[BladeReduce[top, targs, "Numeric" -> kin], 1800, $Aborted];
masters = res["Masters"];
Print["masters: ", Length[masters]];
seeds = Rest /@ (List @@ # & /@ masters);
drR = TimeConstrained[DimensionalRecurrence[top, "BOX", masters, seeds, Direction -> "Raising", Method -> "Blade"], 3600, $Aborted];
CM = drR["RaisingDRRMatrix"] /. normD;
drL = TimeConstrained[DimensionalRecurrence[top, "BOX", masters, seeds, Direction -> "Lowering", Method -> "Blade"], 3600, $Aborted];
LM = drL["LoweringDRRMatrix"] /. normD;
n = Length[masters];
Print["dims: ", Dimensions[CM], "/", Dimensions[LM]];
Id = IdentityMatrix[n];
Pn = N[(CM /. kin /. d -> 8 + 2) . (LM /. kin /. d -> 8) - Id];
Qn = N[(LM /. kin /. d -> 8 - 2) . (CM /. kin /. d -> 8) - Id];
Print["closure d=8: ||C(10)L(8)-I||=", Max[Abs[Pn]], "  ||L(6)C(8)-I||=", Max[Abs[Qn]]];
cm = CM /. kin; lm = LM /. kin;
dtC = TimeConstrained[Together[Det[Map[Together, cm, {2}]]], 900, $Aborted];
dtL = TimeConstrained[Together[Det[Map[Together, lm, {2}]]], 900, $Aborted];
If[dtC =!= $Aborted && dtL =!= $Aborted,
  Print["det C: num=", Factor[Numerator[dtC]], "  den=", Factor[Denominator[dtC]]];
  Print["det L: num=", Factor[Numerator[dtL]], "  den=", Factor[Denominator[dtL]]];
  Print["det C d-极点: ", If[Denominator[dtC] === 1, "无 (多项式)", "有"]];
  Print["det L 有限零点: ", If[FreeQ[Numerator[dtL], d], "无", "有"]],
  Print["det TIMEOUT"]];
DumpSave["oneloop_Box_drr.mx", {CM, LM, masters}];
Print["DONE"];
