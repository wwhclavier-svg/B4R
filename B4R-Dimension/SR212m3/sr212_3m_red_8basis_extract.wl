Get["Common.wl"];
Get["sr212_3m_red_8basis.mx"];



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
