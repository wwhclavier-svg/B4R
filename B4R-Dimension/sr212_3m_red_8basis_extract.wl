Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["sr212_3m_red_8basis.mx"];
fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
kinFacDen[c_] := DeleteDuplicates[DeleteCases[FactorList[Denominator[Together[c]]][[All,1]], _?NumericQ]];
Print["=== 8-master 基下约化系数 d 极点 / 运动学分母因子 ==="];
Do[
  expr = rulesA[t];
  Do[
    c = Together[Coefficient[expr, mm]];
    If[c =!= 0,
      dp = numRoots[Denominator[c], d];
      kf = kinFacDen[c];
      Print[ToString[cleanName[t],InputForm], "  ->  ", ToString[cleanName[mm],InputForm],
        "   d极点=", If[dp==={},"—",ToString[dp,InputForm]],
        "   运动学=", ToString[kf, InputForm]];
    ],
    {mm, masters}];
  Print[],
  {t, targets}];
Print["DONE"];
