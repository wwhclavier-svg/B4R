(* 分析 lowering DRR 矩阵: 极点, 行列式零点, 与 raising 对比 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["sr212_lowering_drr.mx"];

(* 用局部 d *)
privD = FIDev`FIDRR`Private`d;
LMd = LM /. privD -> d;
prefLocal = pref[d] /. privD -> d;
labels = {"j[1,0,1,0,0]","j[1,1,1,0,0]","j[0,1,0,1,1]","j[0,1,-1,1,1]",
          "j[1,0,1,0,1]","j[1,-1,1,-1,1]","j[1,1,1,1,0]","j[1,1,1,1,1]"};

numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly,var] || !PolynomialQ[poly,var], Return[{}]];
  fl = FactorList[poly]; roots={};
  Do[fac=fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol=Quiet[Solve[fac==0,var]]; If[Length[sol]>0, root=var/.First[sol]; If[NumericQ[root], AppendTo[roots,root]]],
    {i,Length[fl]}];
  Sort[DeleteDuplicates[roots]]];
kinFacDen[c_] := DeleteDuplicates[DeleteCases[FactorList[Denominator[Together[c]]][[All,1]], _?NumericQ]];

Print["Lowering prefactor = ", prefLocal];
Print["Lowering L matrix dims: ", Dimensions[LMd]];
Print[];

(* 打印非零元 (截断) *)
Do[
  Do[
    c = Together[LMd[[i,j]]];
    If[c =!= 0,
      fc = Factor[c]; sfc = ToString[fc, InputForm];
      If[StringLength[sfc] > 200, sfc = StringTake[sfc,197] <> "..."];
      Print["L[",i,",",j,"] = ", sfc];
    ],
    {j, Length[LMd[[i]]]}];
  Print[],
  {i, Length[LMd]}];

(* 各元素 d 极点与运动学因子 *)
Print["=== 各非零元 d 极点 / 运动学分母 ==="];
Do[
  Do[
    c = Together[LMd[[i,j]]];
    If[c =!= 0,
      dp = numRoots[Denominator[c], d]; kf = kinFacDen[c];
      Print["L[",i,",",j,"]: d极点=", If[dp==={},"—",ToString[dp,InputForm]], "  运动学=", ToString[kf, InputForm]];
    ],
    {j, Length[LMd[[i]]]}],
  {i, Length[LMd]}];

(* 行列式 *)
Print["\n=== 行列式 det(L) ==="];
detL = Together[Det[LMd]];
Print["det(L) = ", ToString[Factor[detL], InputForm]];
detNum = Numerator[detL]; detDen = Denominator[detL];
Print["det(L) 分子 d 零点: ", ToString[numRoots[detNum, d], InputForm]];
Print["det(L) 分子运动学因子: ", ToString[kinFacDen[detNum], InputForm]];
Print["det(L) 分母 d 极点: ", ToString[numRoots[detDen, d], InputForm]];
Print["det(L) 分母运动学因子: ", ToString[kinFacDen[detDen], InputForm]];
DumpSave["sr212_lowering_analysis.mx", {LMd, detL, prefLocal}];
Print["\nSaved sr212_lowering_analysis.mx"];
Print["DONE"];
