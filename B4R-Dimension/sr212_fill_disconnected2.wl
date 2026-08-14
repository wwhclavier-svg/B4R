(* 补齐不连通行 (msq=1,s=3/2), 验 C·L=I *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* 读连通行 (3,4,5,6,8), 数值 msq=1,s=3/2 *)
Get["sr212_raising_subgraph2.mx"];
Cd = CdNew;
Print["CdNew dims: ", Dimensions[Cd]];

(* 1-loop 等质量 bubble 约化: B[2,1]=B[1,2]=(2-d)/5 T + (2d-6)/5 B11 (msq=1) *)
cB = (2 d - 6)/5;   (* B11 系数 *)
cT = (2 - d)/5;     (* tadpole 系数 *)
totB = 2 cB; totT = 2 cT;
tadRatio = (2 - d)/2;   (* T[2]/T[1] at msq=1 *)

Cd[[1]] = Table[0, 8]; Cd[[1,1]] = tadRatio^2;
Cd[[2]] = Table[0, 8];
Cd[[2,1]] = totT * tadRatio;
Cd[[2,2]] = totB * tadRatio;
Cd[[7]] = Table[0, 8];
Cd[[7,1]] = totT^2;
Cd[[7,2]] = 2 totB totT;
Cd[[7,7]] = totB^2;

Print["C[1,*] = ", Together[Cd[[1]]]];
Print["C[2,*] = ", Together[Cd[[2]]]];
Print["C[7,*] = ", Together[Cd[[7]]]];

(* 读 lowering L, 代 msq=1,s=3/2 *)
Get["sr212_lowering_drr.mx"];
Ld = (LM /. FIDev`FIDRR`Private`d -> d) /. {msq -> 1, s -> 3/2};

(* 互逆检查 *)
Id = IdentityMatrix[8];
P = Together[(Cd /. d -> d + 2) . Ld - Id];
Q = Together[(Ld /. d -> d - 2) . Cd - Id];
Print["\n=== C(d+2)L(d) - I ==="];
Print["  Max abs numerator = ", Max[Abs[Cases[Flatten[P], _Integer, Infinity]] /. {} -> 0]];
Print["  zero? ", Simplify[P == 0]];
Print["=== L(d-2)C(d) - I ==="];
Print["  Max abs numerator = ", Max[Abs[Cases[Flatten[Q], _Integer, Infinity]] /. {} -> 0]];
Print["  zero? ", Simplify[Q == 0]];
Print["  (若 False, 前 3x3 子块差异:)"];
Print["  P[[1;;3,1;;3]] = ", Together[P[[1;;3,1;;3]]] // MatrixForm];
DumpSave["sr212_fill_disconnected2.mx", {Cd, Ld, P, Q}];
Print["Saved sr212_fill_disconnected2.mx"];
Print["DONE"];
