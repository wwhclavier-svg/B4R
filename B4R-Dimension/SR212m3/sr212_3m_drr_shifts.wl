(* sr212_3m_drr_shifts.wl — 快速检查: raising/lowering 移位表与前置因子极点 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s},
  "Top" -> {1, 0, 1, 0, 1}
]];
top = Topology["SR212m3"];

{prefL, rulesL} = LoweringDRR[top];
{prefR, rulesR} = RaisingDRR[top];

norm = {x_Symbol /; SymbolName[x] === "d" :> d};
prefLn = prefL[d] /. norm;
Print["== Lowering (d->d+2) prefactor: ", Factor[prefLn /. d -> dvar] /. dvar -> d];
Print["   prefactor poles in d: ", Solve[Denominator[Together[prefLn]] == 0, d]];
Print["   number of lowering shifts: ", Length[rulesL]];
Print["   lowering shift vectors (dv): ", Union[rulesL[[All, 2]]]];
Print[""];
Print["== Raising (d->d-2) prefactor: ", prefR[d]];
Print["   number of raising shifts: ", Length[rulesR]];
Print["   raising shift vectors (dv): ", Union[rulesR[[All, 2]]]];

(* 4 个带极点目标的 raising 伙伴 *)
poleTargets = {{1,-3,1,0,1}, {1,0,1,-3,1}, {1,-2,1,-1,1}, {1,-1,1,-2,1}};
shiftsR = Union[rulesR[[All, 2]]];
partners = Union[Flatten[Table[nu + sh, {nu, poleTargets}, {sh, shiftsR}], 1]];
partnerInfo = SortBy[{#, ( #[[1]]-1)+(#[[3]]-1)+(#[[5]]-1), Abs[#[[2]]]+Abs[#[[4]]]} & /@ partners, {Last, #[[2]] &}];
Print[""];
Print["== raising partners of the 4 pole targets (", Length[partners], " total):"];
Do[Print["   ", p[[1]], "  dot=", p[[2]], " rank=", p[[3]]], {p, partnerInfo}];
Print["DONE"];
