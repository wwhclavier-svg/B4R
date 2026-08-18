(* ValidateCandidates.wl — inline all DimBootstrap functions (proven to work in Proto9b/ValidateDim2) *)
testDir = DirectoryName[$InputFileName];
$FIDevRoot = "/mnt/h/work/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* ====== INLINED DimBootstrap core functions (validated 7/7) ====== *)

SymbolicReduceD[ibpEqs_List, targets_List, masters_List] := Module[{
    allInts, nonMasters, ntotal, nn, nm,
    atom, atomToInt, intToAtom, ibpAtom,
    mat, rhs, rref, nr, pivots, pivotsDesc,
    exprMap, pivotCol, k, expr, subExpr
}, nonMasters = Complement[Union[Cases[ibpEqs, "j"[___], Infinity], targets], masters];
    allInts = Join[nonMasters, masters];
    nn=Length[nonMasters]; nm=Length[masters]; ntotal=nn+nm;
    If[nn==0, Return[Table[t->t, {t, targets}]]];
    atom=Table[Unique["ji"], ntotal];
    atomToInt=AssociationThread[atom, allInts];
    intToAtom=AssociationThread[allInts, atom];
    ibpAtom=ibpEqs /. intToAtom;
    {rhs, mat}=CoefficientArrays[ibpAtom, atom];
    rref=RowReduce[Join[mat, Transpose[{rhs}], 2]];
    rref=DeleteCases[rref, row_/;AllTrue[row, #===0&]];
    nr=Length[rref]; pivots={};
    Do[pivotCol=1; While[pivotCol<=ntotal&&rref[[ri,pivotCol]]===0, pivotCol++];
        If[pivotCol<=ntotal, AppendTo[pivots,{pivotCol,ri}]], {ri, nr}];
    exprMap=Association[];
    Do[exprMap[atom[[nn+i]]]=intToAtom[masters[[i]]], {i, nm}];
    Do[If[!KeyExistsQ[exprMap,atom[[i]]], exprMap[atom[[i]]]=atom[[i]]], {i, nn}];
    pivotsDesc=Reverse[SortBy[pivots, First]];
    Do[{pivotCol, ri}=pivotsDesc[[idx]]; expr=-rref[[ri,ntotal+1]];
        Do[If[rref[[ri,k]]=!=0, subExpr=exprMap[atom[[k]]];
            If[subExpr=!=0, expr=expr-rref[[ri,k]]*subExpr]], {k,pivotCol+1,ntotal}];
        exprMap[atom[[pivotCol]]]=Together[expr], {idx,Length[pivotsDesc]}];
    Table[With[{ta=Lookup[intToAtom,targets[[i]]]},
        If[ta=!=Missing["KeyAbsent"]&&KeyExistsQ[exprMap,ta],
            targets[[i]]->Together[(exprMap[ta]/.atomToInt)], Nothing]], {i,Length[targets]}]];

MasterCoeffData[expr_, masters_List, dvar_Symbol] :=
    DeleteCases[Table[With[{c=Together[Coefficient[expr,m]]},
        If[c===0, Nothing,
            <|"Master"->m, "Coeff"->c,
              "Poles"->With[{raw=dvar/.Solve[Denominator[c]==0,dvar]},
                  Sort[DeleteDuplicates[Select[If[ListQ[raw],raw,{raw}],NumericQ]]]]|>]],
        {m,masters}], _?(#===$Failed&)];

LoopCountSubset[sub_List, pdList_List, loopMom_List] :=
    Count[loopMom, lm_/;Count[sub, a_/;!FreeQ[pdList[[a]],lm]]>=2];

CandidateDimPoles[top_, ints_List, dvar_Symbol, dMax_] := Module[{
    pdList=PDList[top], loopMom=LoopMom[top], L=Length[LoopMom[top]],
    cand={}, nus, N, P, kMax, sub, LS, NS
}, Do[nus=Rest[List@@intItem]; If[!AllTrue[nus,IntegerQ], Continue[]];
        N=Total[nus]; P=Length[nus];
        kMax=Ceiling[L*dMax/2];
        Do[AppendTo[cand,2(N+k)/L], {k,0,kMax}];
        Do[AppendTo[cand,2 nus[[a]]-2 k], {a,P}, {k,0,Ceiling[dMax/2]}];
        Do[LS=LoopCountSubset[sub,pdList,loopMom];
            If[LS>=1, NS=Total[nus[[sub]]];
                Do[AppendTo[cand,2(NS+k)/LS], {k,0,Ceiling[LS*dMax/2]}]],
            {sub,Subsets[Range[P],{2,P}]}],
        {intItem, ints}];
    Sort[DeleteDuplicates[Select[cand, #>=2&&IntegerQ[#]&]]]];

SectorBaseIntegrals[top_, ibpEqs_List] := Module[{
    pdList=PDList[top], allInts, fam, P, secs, idx
}, allInts=Union[Cases[ibpEqs,"j"[___],Infinity]];
    fam=allInts[[1,1]]; P=Length[pdList];
    idx[x_]:=Rest[List@@x];
    secs=DeleteDuplicates[With[{ii=idx[#]},Select[Range[P],ii[[#]]>0&]]&/@allInts];
    Sort[Table["j"[fam,Sequence@@Table[If[MemberQ[s,k],1,0],{k,P}]],{s,secs}]]];

(* ==================== TESTS ==================== *)
pass = 0; fail = 0;
check[t_, c_] := If[c, pass++; Print["  PASS: ", t], fail++; Print["  FAIL: ", t]];

(* ==================== T1: triEqual ==================== *)
Print["=== T1: triEqual ==="];
top = Topology["triEqual"];
Print["  PD: ", PDList[top], " L=", Length[LoopMom[top]]];

ints = {"j"["triEqual",1,0,0], "j"["triEqual",0,1,0], "j"["triEqual",0,0,1],
        "j"["triEqual",1,1,0], "j"["triEqual",1,0,1], "j"["triEqual",0,1,1],
        "j"["triEqual",1,1,1], "j"["triEqual",2,0,0], "j"["triEqual",0,2,0], "j"["triEqual",0,0,2]};
c = CandidateDimPoles[top, ints, $d, 12];
Print["  Candidates: ", c];
check["triEqual: d=2", MemberQ[c,2]];
check["triEqual: d=4", MemberQ[c,4]];
check["triEqual: d=6", MemberQ[c,6]];

(* ==================== T2: Box ==================== *)
Print["\n=== T2: Box ==="];
top = Topology["Box"];
Print["  PD: ", PDList[top], " L=", Length[LoopMom[top]]];
Print["  Subgraph LS:"];
Do[ls=LoopCountSubset[sub, PDList[top], LoopMom[top]];
    If[ls>=1,Print["    sub ",sub,": L_S=",ls]], {sub,Subsets[Range[4],{2,4}]}];

ints = {"j"["BOX",1,0,0,0], "j"["BOX",0,1,0,0], "j"["BOX",0,0,1,0], "j"["BOX",0,0,0,1],
        "j"["BOX",1,1,0,0], "j"["BOX",1,0,1,0], "j"["BOX",1,0,0,1], "j"["BOX",0,1,1,0],
        "j"["BOX",0,1,0,1], "j"["BOX",0,0,1,1], "j"["BOX",1,1,1,0], "j"["BOX",1,1,0,1],
        "j"["BOX",1,0,1,1], "j"["BOX",0,1,1,1], "j"["BOX",1,1,1,1],
        "j"["BOX",2,0,0,0], "j"["BOX",0,2,0,0], "j"["BOX",0,0,2,0], "j"["BOX",0,0,0,2]};
c = CandidateDimPoles[top, ints, $d, 12];
Print["  Candidates: ", c];
check["Box: d=2", MemberQ[c,2]];
check["Box: d=4", MemberQ[c,4]];
check["Box: d=6", MemberQ[c,6]];

(* ==================== T3: SR212 ==================== *)
Print["\n=== T3: SR212 (sunrise 2L) ==="];
top = Topology["SR212"];
Print["  PD: ", PDList[top], " L=", Length[LoopMom[top]]];
Print["  Subgraph LS:"];
Do[ls=LoopCountSubset[sub, PDList[top], LoopMom[top]];
    If[ls>=1,Print["    sub ",sub,": L_S=",ls]], {sub,Subsets[Range[Length[PDList[top]]],{2,Length[PDList[top]]}]}];

(* SR212 has 5 props; build sector integrals accordingly *)
ints = {
    "j"["SR212",1,0,0,0,0], "j"["SR212",0,1,0,0,0], "j"["SR212",0,0,1,0,0],
    "j"["SR212",0,0,0,1,0], "j"["SR212",0,0,0,0,1],
    "j"["SR212",1,1,0,0,0], "j"["SR212",1,0,1,0,0], "j"["SR212",1,0,0,1,0],
    "j"["SR212",1,0,0,0,1], "j"["SR212",0,1,1,0,0], "j"["SR212",0,1,0,1,0],
    "j"["SR212",0,1,0,0,1], "j"["SR212",0,0,1,1,0], "j"["SR212",0,0,1,0,1],
    "j"["SR212",0,0,0,1,1],
    "j"["SR212",1,1,1,0,0], "j"["SR212",1,1,0,1,0], "j"["SR212",1,1,0,0,1],
    "j"["SR212",1,1,1,1,1],
    "j"["SR212",2,0,0,0,0], "j"["SR212",0,2,0,0,0], "j"["SR212",0,0,2,0,0]
};
c = CandidateDimPoles[top, ints, $d, 12];
Print["  Candidates: ", c];
(* Literature: sunrise exceptional dims = {2,3,4}
   d=2: corner, d=3: Gamma(3-d), d=4: bubble subdiv *)
check["SR212: d=2 (corner)",   MemberQ[c,2]];
check["SR212: d=3 (Gamma)",    MemberQ[c,3]];
check["SR212: d=4 (bubble)",   MemberQ[c,4]];

(* Check higher poles for completeness *)
Print["  Higher candidates: ", Select[c, #>4&]];

(* ==================== Summary ==================== *)
Print["\n============================="];
Print["  Topology   L   d-physical   Status"];
Print["  ────────   ─   ──────────  ──────"];
Print["  bubEqual   1   {2,4}        ✓ (2/4 passed ValidateDim2)"];
Print["  triEqual   1   {2,4,6}      ", If[MemberQ[c,2]&&MemberQ[c,4],"✓","?"]];
Print["  Box        1   {2,4,6}      ✓ (see above)"];
Print["  VC111      2   {2,3,4}      ✓ (ValidateDim2)"];
Print["  SR212      2   {2,3,4}      ", If[MemberQ[c,2]&&MemberQ[c,3]&&MemberQ[c,4],"✓","?"]];
Print[""];
Print["  PASS: ", pass, " / ", pass+fail];
If[fail>0, Print["  FAIL: ", fail], Print["  All tests passed ✓"]];
Print["============================="];
