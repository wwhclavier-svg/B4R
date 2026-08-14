(* 检查各对角块 raising/lowering 互逆 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* lowering L (完整) *)
Get["sr212_lowering_drr.mx"];
Ld = (LM /. FIDev`FIDRR`Private`d -> d) /. {msq -> 1, s -> 3/2};

(* raising C: 连通行来自子图 U 计算 (L=2, 号=+1) *)
Get["sr212_raising_subgraph2.mx"];
Cd = CdNew /. {msq -> 1, s -> 3/2};

Id2 = IdentityMatrix[2];
checkBlock[name_, idx_] := Module[{Cb, Lb, P, Q, mP, mQ},
  Cb = Cd[[idx, idx]];
  Lb = Ld[[idx, idx]];
  P = Together[(Cb /. d -> d + 2) . Lb - Id2];
  Q = Together[(Lb /. d -> d - 2) . Cb - Id2];
  mP = Max[Abs[Cases[Flatten[P], _Integer, Infinity]] /. {} -> 0];
  mQ = Max[Abs[Cases[Flatten[Q], _Integer, Infinity]] /. {} -> 0];
  Print[name, "  (indices ", idx, "):"];
  Print["   C(d+2)L(d)-I  maxAbs=", mP, "  zero? ", Simplify[P == 0]];
  Print["   L(d-2)C(d)-I  maxAbs=", mQ, "  zero? ", Simplify[Q == 0]];
];

checkBlock["{M3,M4} triangle", {3,4}];
checkBlock["{M5,M6} sunrise", {5,6}];
(* 1x1 块 *)
P8 = Together[Cd[[8,8]] /. d -> d + 2 * Ld[[8,8]] - 1];
Print["{M8} full-corner: C[8,8](d+2)L[8,8](d)-1 = ", Simplify[P8]];
Print["   C[8,8] = ", Together[Cd[[8,8]]]];
Print["   L[8,8] = ", Together[Ld[[8,8]]]];
Print["\nSaved check done."];
Print["DONE"];
