(* box_kernels3.wl — 右/左零空间的精确验证 (修正版) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["oneloop_Box_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
n = Length[masters];
zerosR = {2, 3, 4, 5};
mp = Table[Count[List @@ m, 1], {m, masters}];
Print["主积分 (传播子数):"];
Do[Print["  m", i, " = j", ToString[List @@ masters[[i]]], "  (", mp[[i]], " 传播子)"], {i, n}];

Print["\n--- 右零空间: R(d*) . v = 0 ---"];
Do[d0 = zerosR[[k]];
  M0 = CMd /. d -> d0;
  idx = Select[Range[n], mp[[#]] === d0 - 1 &];
  chk = AllTrue[idx, Simplify[M0 . UnitVector[n, #]] === ConstantArray[0, n] &];
  Print["d*=", d0, ": 右核维 = ", Length[NullSpace[M0]], ";  R(d*).e_i = 0 对所有 ", d0 - 1,
    "-传播子主积分 (i = ", idx, ")? ", chk],
  {k, Length[zerosR]}];
Print["  交叉核对: 右核基 = ",
  Table[Select[Range[n], NullSpace[CMd /. d -> d0][[b, #]] =!= 0 &], {b, Length[NullSpace[CMd /. d -> d0]]}],
  {d0, zerosR}];

Print["\n--- 左零空间: R(d*)^T . v = 0 (基支撑) ---"];
kernsL = Table[NullSpace[Transpose[CMd /. d -> d0]], {d0, zerosR}];
Do[Print["d*=", zerosR[[k]], ": 左核基支撑: ",
    Table[Select[Range[n], kernsL[[k, b, #]] =!= 0 &], {b, Length[kernsL[[k]]]}]],
  {k, 4}];
Print["左核两两交集维数:"];
Do[Do[If[i < j,
  rk = MatrixRank[Join[kernsL[[i]], kernsL[[j]]]];
  Print["  dim(kerL(", zerosR[[i]], ") ∩ kerL(", zerosR[[j]], ")) = ",
    Length[kernsL[[i]]] + Length[kernsL[[j]]] - rk]],
  {j, 1, 4}], {i, 1, 4}];
Print["DONE"];
