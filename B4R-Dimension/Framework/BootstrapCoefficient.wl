(* BootstrapCoefficient.wl — complete pipeline *)
Off[General::shdw];

Options[BootstrapCoefficient] = {"RM" -> 2, "SM" -> 0, "DRR" -> True};

BootstrapCoefficient[top_, target_, opts : OptionsPattern[]] := Module[{
    r = OptionValue["RM"], sSeed = OptionValue["SM"], doDRR = OptionValue["DRR"],
    candidatePoles, res, rules, expr, dSym, nm,
    ciSym, structure, actualPoles, poleInclusion,
    masters, pd, P, famName, sectorBases, drrResult, cMatrix, prefactor
},
    dMax = 12;
    masters = {}; ciSym = {}; structure = {}; actualPoles = {};

    (* Step 1: Candidate poles from all sector base integrals *)
    pd = PDList[top]; P = Length[pd]; famName = ToString[target[[1]]];
    sectorBases = Flatten[Table[
        "j"[target[[1]], Sequence @@ If[MemberQ[sec, k], 1, 0] & /@ Range[P]],
        {sec, Subsets[Range[P], {1, P}]}]];
    candidatePoles = CandidateDimPoles[top,
        Join[{target}, sectorBases], $d, dMax];

    (* Step 2: KiraReduce *)
    res = KiraReduce[top, Join[{target}, sectorBases],
        "RM" -> r, "SM" -> sSeed, "IntegralFile" -> "bs_coeff", Verbose -> False];

    If[AssociationQ[res] && Length[res["Rules"]] > 0,
        masters = res["Masters"];
        rules = res["Rules"];
        (* Find the rule for our target *)
        targetIdx = Rest[List @@ target];
        Do[
            If[Rest[List @@ rules[[i, 1]]] === targetIdx,
                expr = rules[[i, 2]];
                Break[]],
            {i, Length[rules]}];
        nm = Length[masters];

        (* d-symbol normalize *)
        dSym = Select[Union[Cases[expr, _Symbol, Infinity]],
            StringMatchQ[SymbolName[#], "d"] &, 1];
        If[dSym === {}, dSym = {$d}]; dSym = First[dSym];
        If[dSym =!= $d, expr = expr /. dSym -> $d];

        (* Extract coefficients *)
        ciSym = Table[Together[Coefficient[expr, masters[[mi]]]], {mi, nm}];

        (* Structure analysis *)
        Do[
            If[ciSym[[mi]] === 0, Continue[]];
            t = ciSym[[mi]];
            denom = Denominator[t];
            dps = $d /. Solve[denom == 0, $d];
            dps = Select[If[ListQ[dps], dps, {dps}], NumericQ];
            actualPoles = Union[actualPoles, dps];
            AppendTo[structure,
                <|"i" -> mi, "m" -> masters[[mi]], "c" -> t,
                  "nDeg" -> Exponent[Numerator[t], $d],
                  "dDeg" -> Exponent[denom, $d]|>];
        , {mi, nm}];
    ];

    poleInclusion = Complement[actualPoles, candidatePoles] === {};

    (* Step 3: DRR *)
    If[doDRR && Length[sectorBases] > 0,
        drrResult = DimensionalRecurrence[top, famName, sectorBases,
            Rest[List @@ #] & /@ sectorBases,
            Direction -> "Lowering", Method -> "Native"];
        cMatrix = If[drrResult["LoweringDRRMatrix"] =!= $Failed,
            With[{p = First[Select[Union[Cases[drrResult["LoweringDRRMatrix"], _Symbol, Infinity]],
                Context[#] === "FIDev`Private`" &, 1]]},
                If[Head[p] === Symbol, Together[drrResult["LoweringDRRMatrix"] /. p -> $d],
                    drrResult["LoweringDRRMatrix"]]],
            $Failed];
        prefactor = drrResult["Prefactor"];
    ,
        cMatrix = "N/A"; prefactor = "N/A";
    ];

    <|
        "Status" -> If[Length[masters] > 0 && nm > 0, "OK", "PARTIAL"],
        "Target" -> target, "Masters" -> masters,
        "CandidatePoles" -> candidatePoles,
        "ActualDPoles" -> actualPoles,
        "PoleInclusion" -> poleInclusion,
        "Coefficients" -> ciSym,
        "Structure" -> structure,
        "DRR" -> If[doDRR && MatrixQ[cMatrix],
            <|"LoweringDRRMatrix" -> cMatrix, "Prefactor" -> prefactor|>, "disabled"]
    |>
];

BootstrapReport[result_Association] := Module[{s, cm, nz},
    If[result["Status"] === "FAILED",
        Print["FAILED: ", Lookup[result, "Error", "?"]]; Return[]];

    Print["Target:        ", result["Target"]];
    Print["Masters:       ", result["Masters"]];
    Print["§2 P =         ", result["CandidatePoles"]];
    Print["Actual d-poles:", result["ActualDPoles"]];
    Print["Inclusion:     ", If[result["PoleInclusion"], "YES ✓", "NO"]];

    If[Length[result["Structure"]] > 0,
        Print["§1 c_i(d):"];
        Do[
            s = result["Structure"][[i]];
            Print["  c_", s["i"], " = ", s["c"]];
        , {i, Length[result["Structure"]]}];
    ];

    If[AssociationQ[result["DRR"]] && MatrixQ[result["DRR"]["LoweringDRRMatrix"]],
        cm = result["DRR"]["LoweringDRRMatrix"];
        nz = Count[Flatten[cm /. {$d -> 3, m1 -> 1, s -> 1, msq -> 1} // N // Chop],
            x_ /; Abs[x] > 10^-12];
        Print["§5 DRR: CMatrix ", Dimensions[cm], " with ", nz, " non-zero"];
    ];
];
