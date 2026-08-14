(* Reformat saved SR212m3 ISP rules into a clean Markdown table *)
Get["/home/ykm/work-knowledge/Projects/FIDev/FIDev.wl"];
Get["sr212_3m_isp_rules.m"];

dvar = $d;

numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly];
  roots = {};
  Do[
    fac = fl[[i, 1]];
    If[FreeQ[fac, var], Continue[]];
    sol = TimeConstrained[Solve[fac == 0, var], 30, {}];
    If[MatchQ[sol, {{__Rule}} | {__Rule}],
      root = var /. First[sol];
      If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]
];

coeffInfo[c_] := Module[{tc, den, num, dPoles, dZeros, kinFac},
  tc = Together[c];
  den = Denominator[tc];
  num = Numerator[tc];
  dPoles = If[den === 1, {}, numRoots[den, dvar]];
  dZeros = If[FreeQ[num, dvar], {}, numRoots[num, dvar]];
  kinFac = DeleteCases[Select[
    DeleteCases[FactorList[den][[All, 1]], _?NumericQ],
    FreeQ[#, dvar] &], 1];
  kinFac = If[Length[kinFac] > 3 || Total[LeafCount /@ kinFac] > 200,
    StringJoin["(...", ToString[Length[kinFac]], " factors, leafcount ",
      ToString[Total[LeafCount /@ kinFac]], ")"],
    kinFac];
  {dPoles, dZeros, kinFac}
];

cleanName[m_j] := j["SR212m3", Sequence @@ Drop[List @@ m, 1]];

out = OpenWrite["sr212_3m_isp_reduction_table.txt"];
WriteString[out, "# SR212m3 (3-massive sunrise) ISP reduction coefficients\n\n"];
WriteString[out, "Topology: propagators {1,3,5}=sunrise topsector; {2,4}=ISP (negative indices).\n"];
WriteString[out, "Numeric: msq=1, s=3/2.\n\n"];
WriteString[out, "| target | master | d poles | d zeros | kinematic denominator |\n"];
WriteString[out, "|---|---|---|---|---|\n"];

Do[
  expr = rulesA[t] /. numericRules;
  Do[
    c = Together[Coefficient[expr, m] /. numericRules];
    If[c =!= 0,
      {dp, dz, kf} = coeffInfo[c];
      line = StringJoin[
        "| `", ToString[cleanName[t], InputForm], "` | `",
        ToString[cleanName[m], InputForm], "` | ",
        If[dp === {}, "—", ToString[dp, InputForm]], " | ",
        If[dz === {}, "—", ToString[dz, InputForm]], " | ",
        If[kf === {}, "—", ToString[kf, InputForm]], " |\n"];
      WriteString[out, line]
    ],
    {m, mast}],
  {t, targets}
];
Close[out];
Print["Reformatted sr212_3m_isp_reduction_table.txt"];
