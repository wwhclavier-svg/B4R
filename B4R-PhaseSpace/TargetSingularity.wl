(* TargetSingularity.wl -- analytic singularity-order extraction for 1-loop
   univariate integral families.  No numerical evaluation of the target
   integral: the order alpha_T(s0; nu) is read from the Feynman-parameter
   integrand by scaling analysis at the Landau point.

   alpha_T: T(s) ~ (s-s0)^alpha_T  (negative = pole-type singularity,
   positive = branch zero, 0 = analytic/constant leading term).

   Unified scaling formula at a Landau point zStar (F0 = F(s0), F1 = -dF/ds,
   F = F0 - (s-s0) F1  since F is linear in s for 1-loop):
     F0 ~ A eps^m ,  F1 ~ B eps^q  (eps = scaling of the pinched directions)
     alpha_T = (D + g - m p)/(m - q)
   with p = nu_sum - d/2, D = number of scaled coordinates,
   g = sum of (nu_a - 1) over the pinched (vanishing) propagators.
   - interior critical point (all z*_a > 0): D = n-1 (all variables scale),
     g = 0
   - boundary (some z*_a = 0, propagators a "pinched at endpoint"):
     D = #pinched, g = sum (nu_a - 1) over pinched
   Degenerate case (F0 = 0 identically, massless pseudo-threshold):
     alpha_T = -(nu_sum - d/2)   (endpoint corrections unsupported)
*)

BeginPackage["B4R`TargetSingularity`"]

TargetSingularity::usage = "TargetSingularity[pd, sprule, svar, s0, nu, opts] \
computes the singularity order alpha_T of the 1-loop integral with indices \
nu at s0, by Feynman-parameter scaling (no numerical integration). \
pd: propagator list; sprule: scalar-product replacements; svar: variable; \
s0: candidate point; nu: index vector. Options: \"d\" (dimension, default 4).";

Begin["`Private`"]

(* loop momentum: symbols in pd not appearing in sprule *)
LoopMomentum[pd_List, sprule_List] :=
    First[Complement[Variables[pd], Variables[sprule]], None];

(* shift momentum q_a of propagator a:  D_a = (l - q_a)^2 - m_a^2 *)
qOf[prop_, lmb_] := Module[{lin},
    lin = Coefficient[Expand[prop /. lmb -> t*lmb], t];
    Expand[-(lin /. {lmb*p_ -> p})/2]
];

Symanzik1Loop[pd_List, sprule_List, lmb_Symbol] := Module[{
    n = Length[pd], q, U, F, i, j, a, m2
  },
    q = Table[qOf[pd[[a]], lmb], {a, n}];
    U = Sum[z[a], {a, n}];
    m2 = Table[Expand[q[[a]]^2] - Expand[pd[[a]] /. lmb -> 0], {a, n}];
    F = -Sum[z[i] z[j] Expand[(q[[i]] - q[[j]])^2],
             {i, 1, n}, {j, i + 1, n}] +
        U * Sum[z[a] m2[[a]], {a, n}];
    F = Expand[F /. sprule];
    {U, F}
];

SimplexReduce[expr_, n_Integer] :=
    Expand[expr /. z[n] -> 1 - Sum[z[a], {a, 1, n - 1}]];

(* all critical points: full-gradient system plus single-coordinate faces *)
CriticalPoints[F0_, vars_List] := Module[{grad, eqs, sols, face, solsAll = {}},
    grad = D[F0, #] & /@ vars;
    solsAll = Join[solsAll, Quiet[NSolve[Thread[grad == 0] ~ Join ~ {F0 == 0}, vars]]];
    Do[
        face = Join[Thread[Delete[vars, {k}] -> Table[0, {Length[vars] - 1}]], {vars[[k]]}];
        (* face z_k = 0 with free vars: gradient of F0 in free vars = 0 *)
        Module[{free = Delete[vars, k], gfree},
            gfree = D[F0, #] & /@ free;
            solsAll = Join[solsAll, Quiet[NSolve[
                Thread[(gfree /. vars[[k]] -> 0) == 0] ~ Join ~
                {(F0 /. vars[[k]] -> 0) == 0}, free]]]
        ],
        {k, Length[vars]}];
    DeleteDuplicates[vars /. solsAll]
];

(* first nonzero series order of e in eps; returns {order, coef} or {0,0} *)
FirstOrder[e_] := Module[{m, c},
    c = e /. eps -> 0;
    If[!PossibleZeroQ[c], Return[{0, c}]];
    For[m = 1, m <= 6, m++,
        c = Quiet[SeriesCoefficient[e, {eps, 0, m}]];
        If[!PossibleZeroQ[c], Return[{m, c}]]
    ];
    {0, 0}
];

(* scaling data at critical point zs: {B, D, g, gU, m, q} *)
ScalingData[F0_, F1s_, U0_, vars_, zs_, nu_List, nuExpU_] := Module[{
    n = Length[vars], B, sub, F0e, F1e, Ue, om, oq, ou, Dsc, g, gU
  },
    B = Select[Range[n], Abs[zs[[#]]] < 10^-6 &];
    If[B === {},
        (* interior: all variables scale, measure eps^n, z^(nu-1) constant *)
        sub = Thread[vars -> zs + eps*t];
        Dsc = n; g = 0;
    ,
        sub = Join[
            Thread[Table[vars[[b]], {b, B}] -> eps*t],
            Thread[Table[vars[[c]], {c, Complement[Range[n], B]}] ->
                   Table[zs[[c]], {c, Complement[Range[n], B]}]]];
        Dsc = Length[B]; g = Total[nu[[B]] - 1];
    ];
    F0e = F0 /. sub;
    F1e = F1s /. sub;
    Ue = U0 /. sub;
    om = FirstOrder[F0e]; oq = FirstOrder[F1e]; ou = FirstOrder[Ue];
    (* U^(nu-(L+1)d/2) contributes eps^(u_order * nuExpU) *)
    gU = If[U0 === None, 0, ou[[1]] * nuExpU];
    <|"B" -> B, "D" -> Dsc, "g" -> g, "gU" -> gU, "m" -> om[[1]],
      "mCoef" -> om[[2]], "q" -> oq[[1]], "qCoef" -> oq[[2]]|>
];

(* map user-supplied z-symbols (z1, z2 or any z[k]) onto the package z[a] *)
zMapRules := Join[
    {h_[k_Integer] /; SymbolName[h] === "z" :> z[k]},
    Table[ToExpression["z" <> ToString[k]] -> z[k], {k, 1, 16}]
];

Options[TargetSingularity] = {"d" -> 4, "Verbose" -> False, "Cons" -> {},
    "L" -> 1, "Feynman" -> None, "LoopMom" -> {}, "ExtMom" -> {}};

TargetSingularity[pd_List, sprule_List, svar_Symbol, s0_, nu_List,
    opts:OptionsPattern[]] := Module[{
    n = Length[pd], U, F, F1, vars, crit, sd, alpha, d = OptionValue["d"],
    lmb, F0, F1s, p, verbose = OptionValue["Verbose"],
    cons = OptionValue["Cons"], pd2, L = OptionValue["L"],
    feynman = OptionValue["Feynman"], nuExpU,
    loopmom = OptionValue["LoopMom"], extmom = OptionValue["ExtMom"], firepRes
  },
    p = Total[nu] - L*d/2;
    nuExpU = Total[nu] - (L + 1)*d/2;
    (* Feynman input: explicit {U, F} skips the 1-loop Symanzik construction *)
    If[feynman =!= None && ListQ[feynman] && Length[feynman] == 2,
        {U, F} = {feynman[[1]], feynman[[2]]} /. zMapRules;
    ,
        (* FIRep backend: construct {U, F} for any loop order from pd + loopmom + extmom *)
        If[loopmom =!= {} && extmom =!= {},
            Quiet[Needs["FIDev`FIRep`"]];
            If[Length[DownValues[FIDev`FIRep`Private`SymanzikPolynomials]] > 0,
                firepRes = FIDev`FIRep`Private`SymanzikPolynomials[
                    pd, loopmom, extmom, sprule];
                {U, F} = {firepRes[[1]], firepRes[[2]]} /. zMapRules /.
                    {h_[k_Integer] /; SymbolName[h] === "x" :> z[k]};
                U = Expand[U]; F = Expand[F];
                If[verbose, Print["  [TS] FIRep U,F constructed (leafcount ",
                    LeafCount[U], ", ", LeafCount[F], ")"]];
            ,
                Return[<|"s0" -> s0, "Type" -> "error", "alphaT" -> 0,
                    "Note" -> "FIRep not loaded: Get FIDev first or pass \"Feynman\""|>]
            ];
        ,
            (* apply momentum conservation to the propagators first *)
            pd2 = If[cons === {}, pd, Expand[pd /. cons]];
            lmb = LoopMomentum[pd2, sprule];
            If[lmb === None,
                Return[<|"s0" -> s0, "Type" -> "error", "alphaT" -> 0,
                    "Note" -> "cannot identify loop momentum"|>]
            ];
            {U, F} = Symanzik1Loop[pd2, sprule, lmb];
        ];
    ];
    F1 = SimplexReduce[F, n];
    vars = Table[z[a], {a, 1, n - 1}];

    (* degenerate: F(s0) identically zero *)
    If[Simplify[F1 /. svar -> s0] === 0,
        Return[<|"s0" -> s0, "Type" -> "degenerate",
            "alphaT" -> -p,
            "Note" -> "massless pseudo-threshold; alpha = -(nu - L d/2), endpoint corrections unsupported"|>]
    ];

    F0 = F1 /. svar -> s0;
    F1s = Simplify[-D[F1, svar]];
    crit = CriticalPoints[F0, vars];
    (* Landau points: F0 = 0 AND gradient = 0 (allow complex pinches on the
       real axis by keeping Re[z] >= 0); drop stationary points with F0 != 0 *)
    crit = DeleteDuplicates[Select[crit,
        (Abs[F0 /. Thread[vars -> #]] < 10^-6) &&
        (And @@ Thread[Re[#] >= -10^-6]) && (Total[Re[#]] <= 1 + 10^-6) &]];
    If[crit === {},
        Return[<|"s0" -> s0, "Type" -> "regular", "alphaT" -> 0,
            "Note" -> "no Landau point at s0"|>]
    ];

    (* take the first critical point with a genuine F0 zero *)
    sd = ScalingData[F0, F1s, If[feynman =!= None, SimplexReduce[U, n], None],
        vars, crit[[1]], nu, nuExpU];
    If[sd["m"] === 0 || sd["m"] <= sd["q"],
        (* m <= q: delta enters at the same or slower rate than eps, so the
           critical point produces no power-law singularity in s *)
        Return[<|"s0" -> s0, "Type" -> "regular", "alphaT" -> 0,
            "Note" -> "critical point with m=" <> ToString[sd["m"]] <>
                " q=" <> ToString[sd["q"]] <> ": no power-law singularity in s"|>]
    ];
    alpha = (sd["D"] + sd["gU"] + sd["g"] - sd["m"] * p)/(sd["m"] - sd["q"]);

    If[verbose, Print["  [TS] zStar=", crit[[1]], " B=", sd["B"],
        " D=", sd["D"], " g=", sd["g"], " gU=", sd["gU"],
        " m=", sd["m"], " q=", sd["q"]]];

    <|"s0" -> s0, "Type" -> If[sd["B"] === {}, "interior-critical", "boundary-critical"],
      "m" -> sd["m"], "q" -> sd["q"], "zStar" -> crit[[1]], "B" -> sd["B"],
      "alphaT" -> Simplify[alpha], "d" -> d, "L" -> L|>
];

End[]
EndPackage[]
