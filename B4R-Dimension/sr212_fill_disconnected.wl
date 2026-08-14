(* 用解析/1-loop 约化补齐 3 个不连通 master 的 raising 行, 验 C·L=I *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* 1-loop 等质量 bubble: B[2,1], B[1,2] 约化到 {B[1,1], T(msq)} *)
SetTopology["BUB1m", Association[
  "Label" -> "1L1P", "Loop" -> {l}, "Leg" -> {p},
  "Propagators" -> {l^2 - msq, (l + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 1}
]];
bubTop = Topology["BUB1m", {msq -> 1, s -> 3/2}];
bubMasters = {j["BUB1m", 1, 1], j["BUB1m", 1, 0], j["BUB1m", 0, 1]};
bubTargets = {j["BUB1m", 2, 1], j["BUB1m", 1, 2]};
bres = BladeReduce[bubTop, bubTargets, bubMasters, "Numeric" -> {msq -> 1, s -> 3/2}];
If[!AssociationQ[bres] || !KeyExistsQ[bres,"Rules"], Print["BUBBLE REDUCE FAIL"]; Quit[]];
brA = Association[bres["Rules"]];
b21 = Together[brA[j["BUB1m",2,1]] /. {msq->1, s->3/2}];
b12 = Together[brA[j["BUB1m",1,2]] /. {msq->1, s->3/2}];
Print["B[2,1] = ", Factor[b21]];
Print["B[1,2] = ", Factor[b12]];
cB11_21 = Together[Coefficient[b21, j["BUB1m",1,1]]];
cB11_12 = Together[Coefficient[b12, j["BUB1m",1,1]]];
cTad_21 = Together[Coefficient[b21, j["BUB1m",1,0]] + Coefficient[b21, j["BUB1m",0,1]]];
cTad_12 = Together[Coefficient[b12, j["BUB1m",1,0]] + Coefficient[b12, j["BUB1m",0,1]]];
Print["B[2,1]: B11 coeff = ", cB11_21, ", Tad coeff = ", cTad_21];
Print["B[1,2]: B11 coeff = ", cB11_12, ", Tad coeff = ", cTad_12];

(* tadpole T[2]/T[1] = (1-d/2) msq^-2 *)
tadRatio = (1 - d/2) msq^(-2);

(* 读取连通行 (3,4,5,6,8) *)
Get["sr212_raising_subgraph2.mx"];
Cd = CdNew;
Print["\nLoaded CdNew dims: ", Dimensions[Cd]];

(* Row 1: tadpole^2 *)
Cd[[1]] = Table[0, 8];
Cd[[1,1]] = tadRatio^2;

(* Row 2: bubble*tadpole, U=(x1+x2)x3 *)
Cd[[2]] = Table[0, 8];
Cd[[2,1]] = (cTad_21 + cTad_12) * tadRatio;   (* T*T -> M1 *)
Cd[[2,2]] = (cB11_21 + cB11_12) * tadRatio;   (* B11*T -> M2 *)

(* Row 7: bubble*bubble, U=(x1+x2)(x3+x4) *)
Cd[[7]] = Table[0, 8];
(* (B21+B12)(B21+B12) 展开: 每一项 bubble 因子约化到 {B11, T} *)
totB11 = cB11_21 + cB11_12;
totTad = cTad_21 + cTad_12;
Cd[[7,1]] = totTad^2;                          (* T*T -> M1 *)
Cd[[7,2]] = totB11 * totTad + totTad * totB11; (* B11*T + T*B11 -> M2 (两 bubble 对称) *)
Cd[[7,7]] = totB11^2;                          (* B11*B11 -> M7 *)

Print["\n=== 补齐后的 C (前 3 行因子化) ==="];
Do[Print["C[", i, ",*] = ", Together[Cd[[i]]]], {i, 1, 3}];
Print["C[7,*] = ", Together[Cd[[7]]]];

(* 读 lowering L *)
Get["sr212_lowering_drr.mx"];
Ld = LM /. FIDev`FIDRR`Private`d -> d;

(* 互逆检查: C(d+2) L(d) 和 L(d-2) C(d) *)
P = Together[(Cd /. d -> d + 2) . Ld];
Q = Together[(Ld /. d -> d - 2) . Cd];
Id = IdentityMatrix[8];
Print["\n=== C(d+2) L(d) - I  (应全零) ==="];
Print["  Max abs = ", Max[Abs[Cases[Flatten[Together[P - Id]], _Integer, Infinity]] /. {} -> 0]];
Print["  zero? ", Simplify[Together[P - Id] == 0] || Simplify[Together[P - Id] === 0]];
Print["=== L(d-2) C(d) - I  (应全零) ==="];
Print["  Max abs = ", Max[Abs[Cases[Flatten[Together[Q - Id]], _Integer, Infinity]] /. {} -> 0]];
Print["  zero? ", Simplify[Together[Q - Id] == 0] || Simplify[Together[Q - Id] === 0]];
DumpSave["sr212_fill_disconnected.mx", {Cd, Ld, P, Q, CdNew}];
Print["\nSaved sr212_fill_disconnected.mx"];
Print["DONE"];
