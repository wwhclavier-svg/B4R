(* ValidateDim.wl — DimBootstrap.wl 各组件独立校验 *)
(* 目标: 逐一用已知基准验证每个函数 *)

testDir = DirectoryName[$InputFileName];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* ---------- inline: 将 DimBootstrap.wl 的核心函数复制过来 (避免 Get 的文件状态问题) ---------- *)

SymbolicReduceD[ibpEqs_List, targets_List, masters_List] := Module[{
    allInts, nonMasters, ntotal, nn, nm,
    atom, atomToInt, intToAtom, ibpAtom,
    mat, rhs, rref, nr, pivots, pivotsDesc,
    exprMap, pivotCol, k, expr, subExpr,
    missingTargets, unresolvable
},
    nonMasters = Complement[Union[Cases[ibpEqs, "j"[___], Infinity], targets], masters];
    allInts = Join[nonMasters, masters];
    nn = Length[nonMasters]; nm = Length[masters]; ntotal = nn + nm;
    If[nn == 0, Return[Table[t -> t, {t, targets}]]];
    atom = Table[Unique["ji"], ntotal];
    atomToInt = AssociationThread[atom, allInts];
    intToAtom = AssociationThread[allInts, atom];
    ibpAtom = ibpEqs /. intToAtom;
    {rhs, mat} = CoefficientArrays[ibpAtom, atom];
    rref = RowReduce[Join[mat, Transpose[{rhs}], 2]];
    rref = DeleteCases[rref, row_ /; AllTrue[row, # === 0 &]];
    nr = Length[rref];
    pivots = {};
    Do[pivotCol = 1;
        While[pivotCol <= ntotal && rref[[ri, pivotCol]] === 0, pivotCol++];
        If[pivotCol <= ntotal, AppendTo[pivots, {pivotCol, ri}]], {ri, nr}];
    exprMap = Association[];
    Do[exprMap[atom[[nn + i]]] = intToAtom[masters[[i]]], {i, nm}];
    Do[If[!KeyExistsQ[exprMap, atom[[i]]], exprMap[atom[[i]]] = atom[[i]]], {i, nn}];
    pivotsDesc = Reverse[SortBy[pivots, First]];
    Do[{pivotCol, ri} = pivotsDesc[[idx]];
        expr = -rref[[ri, ntotal + 1]];
        Do[If[rref[[ri, k]] =!= 0,
            subExpr = exprMap[atom[[k]]];
            If[subExpr =!= 0, expr = expr - rref[[ri, k]] * subExpr]], {k, pivotCol + 1, ntotal}];
        exprMap[atom[[pivotCol]]] = Together[expr], {idx, Length[pivotsDesc]}];
    Table[With[{ta = Lookup[intToAtom, targets[[i]]]},
        If[ta =!= Missing["KeyAbsent"] && KeyExistsQ[exprMap, ta],
            targets[[i]] -> Together[(exprMap[ta] /. atomToInt)], Nothing]],
        {i, Length[targets]}]
];

PoleOrders[c_, dvar_Symbol, dstar_] := Module[{ser, firstTerm},
    If[c === 0, Return[+Infinity]];
    ser = Series[c, {dvar, dstar, 3}];
    If[ser === 0, Return[+Infinity]];
    firstTerm = First@Normal@ser;
    If[firstTerm === 0, 0, With[{ord = Exponent[firstTerm, dvar - dstar]},
        If[ord === -Infinity, 0, ord]]]];

LoopCountSubset[sub_List, pdList_List, loopMom_List] :=
    Count[loopMom, lm_ /; Count[sub, a_ /; !FreeQ[pdList[[a]], lm]] >= 2];

CandidateDimPoles[top_, ints_List, dvar_Symbol, dMax_] := Module[{
    pdList = PDList[top], loopMom = LoopMom[top], L = Length[LoopMom[top]],
    cand = {}, nus, N, P, kMax, sub, LS, NS
},
    Do[nus = Rest[List @@ intItem];
        If[!AllTrue[nus, IntegerQ], Continue[]];
        N = Total[nus]; P = Length[nus];
        kMax = Ceiling[L*dMax/2];
        Do[AppendTo[cand, 2(N + k)/L], {k, 0, kMax}];
        Do[AppendTo[cand, 2 nus[[a]] - 2 k], {a, P}, {k, 0, Ceiling[dMax/2]}];
        Do[LS = LoopCountSubset[sub, pdList, loopMom];
            If[LS >= 1, NS = Total[nus[[sub]]];
                Do[AppendTo[cand, 2(NS + k)/LS], {k, 0, Ceiling[LS*dMax/2]}]],
            {sub, Subsets[Range[P], {2, P}]}],
        {intItem, ints}];
    Sort[DeleteDuplicates[Select[cand, # >= 2 && IntegerQ[#] &]]]];

MasterCoeffData[expr_, masters_List, dvar_Symbol] :=
    DeleteCases[Table[With[{c = Together[Coefficient[expr, m]]},
        If[c === 0, Nothing,
            <|"Master" -> m, "Coeff" -> c,
              "Poles" -> Sort[DeleteDuplicates[dvar /. Solve[Denominator[c] == 0, dvar]]]|>]],
        {m, masters}], _?(# === $Failed &)];

SectorBaseIntegrals[top_, ibpEqs_List] := Module[{
    pdList = PDList[top], allInts, fam, P, sectors, idx
},
    allInts = Union[Cases[ibpEqs, "j"[___], Infinity]];
    fam = TopologyNameOf[top]; P = Length[pdList];
    idx[x_] := Rest[List @@ x];
    sectors = DeleteDuplicates[
        With[{ii = idx[#]}, Select[Range[P], ii[[#]] > 0 &]] & /@ allInts];
    Sort[Table["j"[fam, Sequence @@ Table[If[MemberQ[sec, k], 1, 0], {k, P}]], {sec, sectors}]]];

TopologyNameOf[top_] := top[[1]];

(* ============================================================ *)
(* 校验 1: LoopCountSubset                                        *)
(* ============================================================ *)
Print["=== Test 1: LoopCountSubset ==="];
topBub = Topology["bubEqual"];
Print["bubEqual PD: ", PDList[topBub]];
Print["bubEqual LoopMom: ", LoopMom[topBub]];
(* bubEqual: PD={l^2-m1, -m1+(l+p1)^2}, L=1 *)
(* {1,2} = both propagators: l appears in PD[1] (l^2-m1) and PD[2] needs p1, not just l.
   Check: PD[2] = -m1+(l+p1)^2 = -m1 + l^2 + 2l·p1 + p1^2 → contains l *)
Print["  LS[{1,2}] = ", LoopCountSubset[{1,2}, PDList[topBub], LoopMom[topBub]], " (expect 1)"];
Print["  LS[{1}] = ", LoopCountSubset[{1}, PDList[topBub], LoopMom[topBub]], " (expect 0)"];

topVC = Topology["VC111"];
Print["\nVC111 PD: ", PDList[topVC]];
Print["VC111 LoopMom: ", LoopMom[topVC]];
(* VC111: PD={l1^2-m1, l2^2-m2, (l1+l2)^2-m3}, L={l1,l2} *)
Print["  LS[{1,3}] = ", LoopCountSubset[{1,3}, PDList[topVC], LoopMom[topVC]], " (expect 1, l1 common)"];
Print["  LS[{2,3}] = ", LoopCountSubset[{2,3}, PDList[topVC], LoopMom[topVC]], " (expect 1, l2 common)"];
Print["  LS[{1,2}] = ", LoopCountSubset[{1,2}, PDList[topVC], LoopMom[topVC]], " (expect 0, no shared lm)"];
Print["  LS[{1,2,3}] = ", LoopCountSubset[{1,2,3}, PDList[topVC], LoopMom[topVC]], " (expect 2)"];

(* ============================================================ *)
(* 校验 2: CandidateDimPoles — 单积分手工追踪                    *)
(* ============================================================ *)
Print["\n=== Test 2: CandidateDimPoles trace ==="];
(*
   Manual trace for j[bubEqual, 2, 1], dMax=10:
   nus={2,1}, N=3, P=2, L=1
   (a) d=2(N+k)/L=2(3+k) → d=6,8,10,12,... (k=0,1,2,...)
   (b) corner: nu1=2 → d=4-2k → d=4,2,0,-2,...; nu2=1 → d=2-2k → d=2,0,-2,...
   (c) subsets: only {1,2}, LS=1, NS=3 → d=2(3+k) → d=6,8,10,...
   → candidates (d≥2, integer) = {2,4,6,8,10,12,...}
   For dMax=10: {2,4,6,8,10,12}
*)
candTest = CandidateDimPoles[topBub, {"j"["bubEqual", 2, 1]}, $d, 10];
Print["bubEqual j[2,1] candidates (dMax=10): ", candTest];
Print["  Expected: {2,4,6,8,10,12}"];

(*
   Manual trace for j[bubEqual, 0, 1], dMax=10:
   nus={0,1}, N=1, P=2, L=1
   (a) d=2(1+k)/1 → d=2,4,6,8,10,...
   (b) nu1=0 → d=0-2k → none; nu2=1 → d=2-2k → d=2,0,-2,...
   (c) {1,2}: LS=1, NS=1 → d=2(1+k) → d=2,4,6,...
   → {2,4,6,8,10,12}
*)
candTest2 = CandidateDimPoles[topBub, {"j"["bubEqual", 0, 1]}, $d, 10];
Print["bubEqual j[0,1] candidates: ", candTest2];
Print["  Expected: {2,4,6,8,10,12}"];

(*
   Manual trace for VC111 j[1,1,1], dMax=10:
   nus={1,1,1}, N=3, P=3, L=2
   (a) d=2(3+k)/2 = d=3+k → d=3,4,5,6,7,8,9,10,11,...
   (b) corners: nu=1 → d=2-2k → d=2
   (c) {1,2}: LS=0 → skip. {1,3}: LS=1, NS=2 → d=2(2+k)/1=4+2k → d=4,6,8,...
       {2,3}: LS=1, NS=2 → d=4,6,8,...
       {1,2,3}: LS=2, NS=3 → d=2(3+k)/2 = 3+k → d=3,4,5,...
   → {2,3,4,5,6,7,8,9,10,11}
*)
candVC = CandidateDimPoles[topVC, {"j"["VC111", 1, 1, 1]}, $d, 10];
Print["VC111 j[1,1,1] candidates (dMax=10): ", candVC];
Print["  Expected: {2,3,4,5,6,7,8,9,10,11}"];

(* ============================================================ *)
(* 校验 3: CandidateDimPoles 全系统的积分                        *)
(* ============================================================ *)
Print["\n=== Test 3: CandidateDimPoles over full IBP system ==="];
(* Prepare full IBP system for VC111 *)
seeds = IBPSeeds[{1, 1, 1}, 2, 0];
ibp = GenerateIBPSeeds[topVC, seeds];
ibp = ZeroSectorFilter[ibp, PDList[topVC], SPRule[topVC], LoopMom[topVC], ExtMom[topVC]];
ibp = TadpoleReduction[ibp, PDList[topVC], LoopMom[topVC], ExtMom[topVC]];
ibpK = ibp /. {m1 -> 1, m2 -> 1, m3 -> 1};
allF = Union[Cases[ibpK, "j"[___], Infinity]];
Print["Integrals in VC111 r=2 system: ", Length[allF]];
Print["  Samples: ", Take[allF, UpTo[5]]];

(* CandidateDimPoles over all integrals *)
candAll = CandidateDimPoles[topVC, allF, $d, 10];
Print["All-system candidates: ", candAll];
Print["  Known physical: {2,3,4}"];
Print["  Inclusion check: ",
    If[SubsetQ[candAll, {2, 3, 4}], "PASS", "FAIL — {2,3,4} not all in candidate set!"]];

(* ----------
   Also test bubEqual full system
   ---------- *)
seedsB = IBPSeeds[{1, 1}, 3, 0];
ibpB = GenerateIBPSeeds[topBub, seedsB];
ibpB = ZeroSectorFilter[ibpB, PDList[topBub], SPRule[topBub], LoopMom[topBub], ExtMom[topBub]];
ibpB = TadpoleReduction[ibpB, PDList[topBub], LoopMom[topBub], ExtMom[topBub]];
allFB = Union[Cases[ibpB, "j"[___], Infinity]];
candAllB = CandidateDimPoles[topBub, allFB, $d, 10];
Print["\nbubEqual all-system candidates: ", candAllB];
Print["  Known physical: {2,4}"];
Print["  Inclusion check: ",
    If[SubsetQ[candAllB, {2,4}], "PASS", "FAIL"]];

(* ============================================================ *)
(* 校验 4: PoleOrders                                            *)
(* ============================================================ *)
Print["\n=== Test 4: PoleOrders ==="];
Print["  (-3+d)/(-1+d) at d=1: ", PoleOrders[(-3 + $d)/(-1 + $d), $d, 1], " (expect -1, simple pole)"];
Print["  (-3+d)/(-1+d) at d=3: ", PoleOrders[(-3 + $d)/(-1 + $d), $d, 3], " (expect 0, regular)"];
Print["  (d-2)^2 / (d-3) at d=2: ", PoleOrders[($d-2)^2/($d-3), $d, 2], " (expect 2, double zero)"];
Print["  (d-2)^2 / (d-3) at d=3: ", PoleOrders[($d-2)^2/($d-3), $d, 3], " (expect -1, simple pole)"];
Print["  1 / (d-2) at d=4: ", PoleOrders[1/($d-2), $d, 4], " (expect 0, regular)"];

(* ============================================================ *)
(* 校验 5: SectorBaseIntegrals                                   *)
(* ============================================================ *)
Print["\n=== Test 5: SectorBaseIntegrals ==="];
Print["  bubEqual sectors: ", SectorBaseIntegrals[topBub, ibpB]];
Print["    Expected: {j[bubEqual,1,0], j[bubEqual,0,1], j[bubEqual,1,1]}"];
Print["  VC111 sectors: ", SectorBaseIntegrals[topVC, ibpK]];
Print["    Expected: {j[VC111,1,0,0], j[VC111,0,1,0], j[VC111,0,0,1], j[VC111,1,1,0], j[VC111,1,0,1], j[VC111,0,1,1], j[VC111,1,1,1]}"];

(* ============================================================ *)
(* 校验 6: SymbolicReduceD + MasterCoeffData + 极点提取          *)
(* ============================================================ *)
Print["\n=== Test 6: bubEqual end-to-end reduction + pole extraction ==="];
m6 = {"j"["bubEqual", 1, 1], "j"["bubEqual", 1, 2], "j"["bubEqual", 1, 0], "j"["bubEqual", 0, 1]};
t6 = {"j"["bubEqual", 2, 1], "j"["bubEqual", 1, 3]};
red6 = SymbolicReduceD[ibpB, t6, m6];
Print["  Resolved: ", Length[red6], "/", Length[t6]];
Do[
    Print["  ", red6[[i, 1]]];
    coeffData = MasterCoeffData[red6[[i, 2]], m6, $d];
    Do[
        Print["    c[", cd["Master"], "] = ", Short[cd["Coeff"], 3]];
        Print["      d-poles: ", cd["Poles"],
            If[MemberQ[cd["Poles"], d -> 2] || MemberQ[cd["Poles"], d -> 4],
               "", " ← WARNING: expected physical poles {2,4}"]];
    , {cd, coeffData}],
    {i, Length[red6]}
];

(* Verify: Substitute proto5 output back for cross-check *)
Print["\n  Cross-check with Proto5 (bubEqual symbolic-d):"];
Print["  Proto5 j[2,1] coeffs: c[j[1,2]]=1 (no d-pole), c[j[1,0]]=(d-2)/(2 m1 s) (no d-pole), c[j[0,1]]=(2-d)/(2 m1 s) (no d-pole)"];

(* ============================================================ *)
(* 校验 7: VC111 r=3 符号 d 约化                                  *)
(* ============================================================ *)
Print["\n=== Test 7: VC111 r=3 ==="];
seeds7 = IBPSeeds[{1, 1, 1}, 3, 0];
ibp7 = GenerateIBPSeeds[topVC, seeds7];
ibp7 = ZeroSectorFilter[ibp7, PDList[topVC], SPRule[topVC], LoopMom[topVC], ExtMom[topVC]];
ibp7 = TadpoleReduction[ibp7, PDList[topVC], LoopMom[topVC], ExtMom[topVC]];
ibp7K = ibp7 /. {m1 -> 1, m2 -> 1, m3 -> 1};
m7 = {"j"["VC111", 1, 1, 1], "j"["VC111", 1, 0, 1], "j"["VC111", 0, 1, 1],
      "j"["VC111", 1, 1, 0], "j"["VC111", 1, 0, 0], "j"["VC111", 0, 1, 0], "j"["VC111", 0, 0, 1]};
t7 = {"j"["VC111", 2, 1, 1], "j"["VC111", 1, 2, 1], "j"["VC111", 1, 1, 2], "j"["VC111", 3, 1, 1]};
red7 = SymbolicReduceD[ibp7K, t7, m7];
Print["  Resolved: ", Length[red7], "/", Length[t7]];
Do[
    Print["  ", red7[[i, 1]]];
    coeffData = MasterCoeffData[red7[[i, 2]], m7, $d];
    Do[
        Print["    c[", cd["Master"], "] d-poles: ", cd["Poles"]];
        If[Length[cd["Poles"]] > 0,
            poles = cd["Poles"] /. Rule[d, val_] :> val;
            allIntPolesHead = Complement[Select[poles, IntegerQ], {1}];
            If[Complement[allIntPolesHead, {2, 3, 4}] =!= {},
                Print["      WARNING: unexpected pole(s) outside {2,3,4}: ", Complement[allIntPolesHead, {2,3,4}]]]
        ];
    , {cd, coeffData}],
    {i, Length[red7]}
];

(* ============================================================ *)
(* 校验 8: 交叉核验 — Proto5 (bubEqual) 输出比对                  *)
(* ============================================================ *)
Print["\n=== Test 8: Cross-validation with Proto5 output ==="];
(* Proto5 bubEqual j[2,1]:
   c[j[1,2]]=1, c[j[1,0]]=(-2+d)/(2 m1 s), c[j[0,1]]=(2-d)/(2 m1 s) — all no d-poles
   The simpler RREF approach should reproduce these *)
red6Map = Association[red6];
With[{expr21 = red6Map["j"["bubEqual", 2, 1]]},
    Print["  j[2,1] coefficient on j[1,2]: ", Together[Coefficient[expr21, "j"["bubEqual", 1, 2]]]];
    If[Together[Coefficient[expr21, "j"["bubEqual", 1, 2]]] === 1,
        Print["    MATCH Proto5 (c=1)"],
        Print["    MISMATCH Proto5"]
    ]
];

(* ============================================================ *)
(* 校验 9: 与文献对比 — CandidateDimPoles 物理极点完整性            *)
(* ============================================================ *)
Print["\n=== Test 9: Physical pole coverage ==="];
(*
   bubEqual: physical poles = {2,4} (bubble divergence at d=2, Gamma poles)
   VC111/sunrise: physical poles = {2,3,4}
     d=2: from bubble subdivergence + corner Gamma(d/2-1)
     d=3: from full-graph Gamma(3-d) → pole at d=3
     d=4: from bubble subgraph d=2(N_sub+k)/L_sub with N_sub=2, L_sub=1
*)
Print["  bubEqual physical: {2,4} — candidate coverage: ",
    If[SubsetQ[candAllB, {2,4}], "PASS ✓", "FAIL ✗"]];
Print["  VC111 physical: {2,3,4} — candidate coverage: ",
    If[SubsetQ[candAll, {2, 3, 4}], "PASS ✓", "FAIL ✗"]];

Print["\n=== ValidateDim done ==="];
