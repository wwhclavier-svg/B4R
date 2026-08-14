(* DRR 8x8 矩阵打印 + 极点/行列式零点/约化系数极点对比 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["sr212_3m_drr8.mx"];

fam = "SR212m3";
cleanName[m_j] := j[fam, Sequence @@ Drop[List @@ m, 1]];

(* 用局部 d 替换 Private d *)
privD = FIDev`FIDRR`Private`d;
CMd = CM /. privD -> d;

(* 主积分标签 *)
labels = {"j[1,0,1,0,0]","j[1,1,1,0,0]","j[0,1,0,1,1]","j[0,1,-1,1,1]",
          "j[1,0,1,0,1]","j[1,-1,1,-1,1]","j[1,1,1,1,0]","j[1,1,1,1,1]"};

Print["=============================================="];
Print["SR212m3 sunrise — raising DRR 8x8 matrix"];
Print["M_i(d-2) = Sum_j C[i,j](d,msq,s) M_j(d)"];
Print["=============================================="];
Print["Masters: ", labels];
Print[];

(* 打印矩阵 (因子化, 截断过长项) *)
Do[
  Do[
    c = Together[CMd[[i,j]]];
    If[c =!= 0,
      fc = Factor[c];
      sfc = ToString[fc, InputForm];
      If[StringLength[sfc] > 240, sfc = StringTake[sfc, 237] <> "..."];
      Print["C[", i, ",", j, "] = ", sfc];
    ],
    {j, Length[CMd[[i]]]}];
  Print[],
  {i, Length[CMd]}];

(* 提取每个非零元素的 d 极点与运动学分母因子 *)
numRoots[poly_, var_] := Module[{fl, roots, fac, sol, root},
  If[FreeQ[poly, var] || !PolynomialQ[poly, var], Return[{}]];
  fl = FactorList[poly]; roots = {};
  Do[fac = fl[[i,1]]; If[FreeQ[fac,var], Continue[]];
    sol = Quiet[Solve[fac==0,var]];
    If[Length[sol]>0, root = var /. First[sol]; If[NumericQ[root], AppendTo[roots, root]]],
    {i, Length[fl]}];
  Sort[DeleteDuplicates[roots]]
];
kinFactorsDen[c_] := Module[{den},
  den = Denominator[Together[c]];
  DeleteCases[FactorList[den][[All,1]], _?NumericQ] // DeleteDuplicates
];

Print["----------------------------------------------"];
Print["各元素 d 极点与运动学分母因子:"];
Print["----------------------------------------------"];
Do[
  Do[
    c = Together[CMd[[i,j]]];
    If[c =!= 0,
      dp = numRoots[Denominator[c], d];
      kf = kinFactorsDen[c];
      Print["C[", i, ",", j, "]:  d极点 = ", If[dp==={},"—",ToString[dp,InputForm]],
        " | 运动学因子 = ", ToString[kf, InputForm]];
    ],
    {j, Length[CMd[[i]]]}],
  {i, Length[CMd]}];

(* 行列式 *)
Print[];
Print["----------------------------------------------"];
Print["行列式 det(C) 因子化:"];
Print["----------------------------------------------"];
detC = Together[Det[CMd]];
Print["det(C) = ", ToString[Factor[detC], InputForm]];

(* 行列式零点: 分子零点 (d) 与运动学零点 *)
detNum = Numerator[detC];
detDen = Denominator[detC];
Print[];
Print["行列式分子 d 零点: ", ToString[numRoots[detNum, d], InputForm]];
Print["行列式分子运动学因子: ", ToString[kinFactorsDen[detNum], InputForm]];
Print["行列式分母 d 极点: ", ToString[numRoots[detDen, d], InputForm]];
Print["行列式分母运动学因子: ", ToString[kinFactorsDen[detDen], InputForm]];

(* 保存干净矩阵 *)
DumpSave["sr212_3m_drr8_clean.mx", {CMd, labels, detC}];
Print[];
Print["Saved sr212_3m_drr8_clean.mx"];
Print["DONE"];
