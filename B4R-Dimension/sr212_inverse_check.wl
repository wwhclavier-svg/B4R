(* 验证 raising C 与 lowering L 的互逆性 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

(* raising C(d): J(d-2) = C(d) J(d) *)
Get["sr212_3m_drr8.mx"];
Cd = CM /. FIDev`FIDRR`Private`d -> d;
Print["C dims: ", Dimensions[Cd]];

(* lowering L(d): J(d+2) = L(d) J(d) *)
Get["sr212_lowering_drr.mx"];
Ld = LM /. FIDev`FIDRR`Private`d -> d;
Print["L dims: ", Dimensions[Ld]];

(* 组合: C(d+2) L(d) 和 L(d-2) C(d) *)
P = Together[Cd /. d -> d + 2 . Ld];
Q = Together[Ld /. d -> d - 2 . Cd];

Id = IdentityMatrix[Length[Cd]];

Print["\n=== C(d+2) L(d) - I ==="];
diffP = Together[P - Id];
Print["  max abs numerator (symbolic) = ", Max[Abs[Cases[Flatten[diffP], _Integer, Infinity]] /. {} -> 0]];
Print["  is zero? ", Simplify[diffP === 0] || Simplify[diffP == 0]];
Print["  前 2 行: ", MatrixForm[diffP[[1;;2]]]];

Print["\n=== L(d-2) C(d) - I ==="];
diffQ = Together[Q - Id];
Print["  is zero? ", Simplify[diffQ === 0] || Simplify[diffQ == 0]];
Print["  前 2 行: ", MatrixForm[diffQ[[1;;2]]]];

(* 检查 C 的第一行 (tadpole²) *)
Print["\n=== C 的第一行 (tadpole² 的 raising) ==="];
Print["  C[1,*] = ", Cd[[1]]];

(* 解析 tadpole² 应满足的 raising: M1(d-2) = (d-2)^2/(4 msq^2) M1(d) *)
Print["\n=== 解析 tadpole² raising (期望) ==="];
Print["  M1(d) = T(msq)^2, T(d)=Gamma(1-d/2) msq^(d-2)"];
Print["  M1(d-2) = Gamma(2-d/2)^2 msq^(2d-4+4) = (1-d/2)^2 msq^-2 M1(d)?"];
(* 更精确: T(d-2)/T(d) = Gamma(2-d/2)/Gamma(1-d/2) * msq^2 = (1-d/2) msq^2 *)
ratio = Gamma[2 - d/2]/Gamma[1 - d/2] * msq^2;
Print["  T(d-2)/T(d) = ", Simplify[ratio], " = (1-d/2) msq^2"];
Print["  M1(d-2)/M1(d) = ", Simplify[ratio^2], " = (1-d/2)^2 msq^4"];
Print["  即 C[1,1] 应等于 (1-d/2)^2 msq^4, 而非 0"];
Print["  实际 C[1,1] = ", Cd[[1,1]]];

DumpSave["sr212_inverse_check.mx", {Cd, Ld, P, Q, diffP, diffQ}];
Print["\nSaved sr212_inverse_check.mx"];
Print["DONE"];
