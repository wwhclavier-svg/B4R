Get["Common.wl"];
Get["sr212_3m_red_8basis.mx"];
(* 按指标向量提取系数, 不依赖 family 字符串/符号 *)
coeffOf[expr_, idx_List] := Module[{mm},
  mm = Cases[expr, j[_, Sequence @@ idx] | j[_, ##]& @@ idx, Infinity];
  mm = Select[mm, Rest[List @@ #] === idx &];
  If[mm === {}, 0, Coefficient[expr, First[mm]]]
];

kinFacDen[c_] := DeleteDuplicates[DeleteCases[FactorList[Denominator[Together[c]]][[All,1]], _?NumericQ]];
Print["=== 8-master 基下约化系数 (d 极点 / 运动学分母) ==="];
Do[
  idx = Rest[List @@ t];
  expr = rulesA[t] /. $d -> d;
  Print["目标 ", ToString[idx], " :"];
  Do[
    c = Together[coeffOf[expr, mmidx]];
    If[c =!= 0,
      dp = numRoots[Denominator[c], d];
      kf = kinFacDen[c];
      Print["   -> M", ToString[mmidx], "   d极点=", If[dp==={},"—",ToString[dp,InputForm]],
        "   运动学=", ToString[kf, InputForm]];
    ],
    {mmidx, {{1,0,1,0,0},{1,1,1,0,0},{0,1,0,1,1},{0,1,-1,1,1},{1,0,1,0,1},{1,-1,1,-1,1},{1,1,1,1,0},{1,1,1,1,1}}}];
  Print[],
  {t, targets}];
Print["DONE"];
