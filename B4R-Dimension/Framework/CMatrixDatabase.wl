(* CMatrixDatabase — Laurent expansion of dimension-recurrence matrix *)
(* Architecture: C[d] = TarasovPrefactor[d] * BladeCoeffMatrix[masses]   *)
(* Laurent: C[4-2*eps] = Series[pref[4-2*eps], {eps,0,order}] * BladeCoeff *)
Off[General::shdw];

BeginPackage["CMatrixDatabase`"];

CMatrixLaurent::usage = "CMatrixLaurent[family, d0, epsMax] returns Laurent expansion of CMatrix[family,d] at d=d0-2*eps.";
CMatrixCoefficient::usage = "CMatrixCoefficient[family, masses] computes the d-independent Blade coefficient matrix.";
TarasovPrefactor::usage = "TarasovPrefactor[family] returns pref[d] as a rational function.";

Begin["`Private`"];

(* === 1. Compute Blade coefficient matrix (d-independent) === *)
CMatrixCoefficient[familyName_String, massRules_List, top_:Automatic] := Module[
    {bladeMasters, masterIdxs, n, shiftRules, pref, shiftedTargets, shiftedByMaster,
     bladeRes, reductionRules, coeffMat},

    (* Load Blade if not already loaded *)
    If[!ValueQ[Blade`BLReduce],
        Get["/tmp/blade/Blade.wl"];
        BLNthreads = 4;
    ];

    (* Load FIDev for Tarasov *)
    If[!ValueQ[Global`FIDevRoot],
        Global`FIDevRoot = "/mnt/h/work/Projects/FIDev";
        Get[FileNameJoin[{Global`FIDevRoot, "FIDev.wl"}]];
    ];

    If[top === Automatic, top = Topology[familyName]];

    (* Define family at arbitrary dimension (use 5 for Blade — d-independent!) *)
    dim0 = 5;
    propagators = Map[Expand, PDList[top]];
    loopMom = LoopMom[top];
    extMom = ExtMom[top];
    spRules = SPRule[top];
    bladeFamilyName = Symbol[familyName <> "Blade"];

    Quiet[
        BLFamilyDefine[bladeFamilyName, dim0 // N,
            propagators, loopMom, extMom, {}, spRules,
            Table[1, {Length[propagators]}],
            massRules]
    ];

    (* Get masters from Blade *)
    Print["  Computing masters with Blade..."];
    (* Trigger a trivial reduction to force Blade to compute masters *)
    Quiet[BLReduce[{BL[bladeFamilyName, Table[1, {Length[propagators]}]]}]];
    bladeMasters = BLFamilyInf[bladeFamilyName]["Masters"];
    Print["  Blade masters: ", Length[bladeMasters], " -> ", bladeMasters];

    n = Length[bladeMasters];
    masterIdxs = bladeMasters[[All, 2]];

    (* Get Tarasov lowering rules *)
    shiftL = TarasovShift[top, Direction -> "Lowering"];
    {prefFunc, shiftRules} = shiftL;

    (* Build shifted targets *)
    shiftedByMaster = <||>;
    allShifted = {};
    Do[
        base = masterIdxs[[i]];
        shifted = {};
        Do[
            newIdx = base + shiftRules[[k, 2]];
            If[Min[newIdx] >= 0,
                AppendTo[shifted, {shiftRules[[k, 1]], BL[bladeFamilyName, newIdx]}];
                AppendTo[allShifted, BL[bladeFamilyName, newIdx]];
            ];
        , {k, Length[shiftRules]}];
        shiftedByMaster[i] = shifted;
    , {i, n}];
    allShifted = DeleteDuplicates[allShifted];
    Print["  Shifted targets: ", Length[allShifted]];

    (* Reduce with Blade *)
    Print["  Reducing..."];
    bladeRes = BLReduce[allShifted];

    (* Build reduction lookup *)
    reductionRules = <||>;
    Do[reductionRules[allShifted[[i]]] = bladeRes[[i]], {i, Length[allShifted]}];

    (* Assemble coefficient matrix *)
    coeffMat = Table[0, {n}, {n}];
    Do[
        shifted = shiftedByMaster[i];
        Do[
            {shiftCoeff, shiftBL} = s;
            rule = reductionRules[shiftBL];
            Do[
                coef = Coefficient[rule, bladeMasters[[j]]];
                If[coef =!= 0,
                    coeffMat[[i, j]] += shiftCoeff * coef;
                ];
            , {j, n}];
        , {s, shifted}];
    , {i, n}];

    Print["  Coefficient matrix assembled."];
    coeffMat
];

(* === 2. Tarasov prefactor === *)
TarasovPrefactor[familyName_String, top_:Automatic] := Module[{},
    If[!ValueQ[Global`FIDevRoot],
        Global`FIDevRoot = "/mnt/h/work/Projects/FIDev";
        Get[FileNameJoin[{Global`FIDevRoot, "FIDev.wl"}]];
    ];
    If[top === Automatic, top = Topology[familyName]];
    shiftL = TarasovShift[top, Direction -> "Lowering"];
    {prefFunc, rules} = shiftL;
    prefFunc[$d]
];

(* === 3. Laurent expansion of CMatrix === *)
CMatrixLaurent[family_String, d0_:4, epsMax_:4, massRules_:{m1->1,m2->1,m3->1}] := Module[
    {coeffMat, pref, n, laurentMat, prefSeries, i, j, epsOrder},

    Print["=== CMatrix Laurent: ", family, " at d=", d0, "-2*eps ===\n"];

    Print["1. Computing Blade coefficient matrix (d-independent)..."];
    coeffMat = CMatrixCoefficient[family, massRules];
    coeffMat = Together[coeffMat /. massRules];
    n = Length[coeffMat];
    Print["   Done. Matrix size: ", n, "x", n];

    Print["\n2. Tarasov prefactor:"];
    pref = TarasovPrefactor[family];
    pref = Together[pref /. massRules];
    Print["   pref(d) = ", pref];

    Print["\n3. Laurent series at d = ", d0, " - 2*eps:"];
    prefSeries = Series[pref /. $d -> d0 - 2*eps, {eps, 0, epsMax}];
    Print["   pref(", d0, "-2*eps) = ", Normal[prefSeries]];

    Print["\n4. Full CMatrix[" <> ToString[d0] <> "-2*eps] up to O(eps^", epsMax, "):"];
    laurentMat = Table[
        If[coeffMat[[i,j]] === 0,
            0,
            Series[coeffMat[[i,j]] * pref /. $d -> d0 - 2*eps, {eps, 0, epsMax}]
        ],
        {i, n}, {j, n}
    ];

    (* Print nonzero entries *)
    Do[
        Do[
            If[coeffMat[[i,j]] =!= 0,
                seriesEntry = Normal[laurentMat[[i,j]]];
                Print["   C[", i, ",", j, "](eps) = ", seriesEntry];
            ];
        , {j, n}];
    , {i, n}];

    Print["\n=== Laurent database built ==="];
    <|
        "Family" -> family,
        "d0" -> d0,
        "epsMax" -> epsMax,
        "MassRules" -> massRules,
        "Masters" -> n,
        "Prefactor" -> pref,
        "PrefactorSeries" -> prefSeries,
        "CoefficientMatrix" -> coeffMat,
        "CMatrixSeries" -> laurentMat
    |>
];

(* === 4. Recurrence solver: M(eps) = C(eps) . M(eps+1) === *)
DimensionalStep::usage = "DimensionalStep[db, masterValues, eps] applies C(eps) to M(eps+1) to get M(eps).";
DimensionalStep[db_Association, MVals_List, epsOrder_Integer] := Module[
    {cMat, n, i, j, k, result},

    n = db["Masters"];
    cMat = Table[
        If[db["CMatrixSeries"][[i,j]] === 0,
            0,
            Normal[db["CMatrixSeries"][[i,j]]]
        ],
        {i, n}, {j, n}
    ];

    (* M_i(eps) = sum_j C_ij(eps) * M_j(eps+1) *)
    (* This is a matrix-vector product, with series multiplication in eps *)

    result = Table[0, {n}];
    Do[
        Do[
            If[cMat[[i,j]] =!= 0,
                result[[i]] += cMat[[i,j]] * MVals[[j]];
            ];
        , {j, n}];
    , {i, n}];

    Table[Series[result[[i]], {eps, 0, epsOrder}], {i, n}]
];

End[];
EndPackage[];

(* === Self-test if run as script === *)
If[$InputFileName =!= "",
    Print["\n=== CMatrixDatabase Self-Test ===\n"];

    Global`FIDevRoot = AbsoluteFileName[
        FileNameJoin[{DirectoryName[$InputFileName], "..", "..", "FIDev"}]
    ];
    Get[FileNameJoin[{Global`FIDevRoot, "FIDev.wl"}]];

    db = CMatrixDatabase`CMatrixLaurent["VC111", 4, 6,
        {m1 -> 1, m2 -> 1, m3 -> 1}];

    Print["\n=== Database Summary ==="];
    Print["Family: ", db["Family"]];
    Print["d0: ", db["d0"]];
    Print["epsMax: ", db["epsMax"]];
    Print["Masters: ", db["Masters"]];
    Print["Prefactor: ", db["Prefactor"]];

    Print["\n=== Numeric eps=0 evaluation ==="];
    c0 = Normal[db["CMatrixSeries"]] /. eps -> 0;
    Print["C(0) = ", MatrixForm[c0]];
    Print["Det[C(0)] = ", Det[c0]];

    Print["\nDone."];
    Quit[];
];
