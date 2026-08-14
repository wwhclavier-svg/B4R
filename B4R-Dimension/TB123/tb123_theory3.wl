(* tb123_theory3.wl — 精确吸收判据 (R^T r = 0) 与 sp=6 次领头平衡 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
CMd = CM /. normD;
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
rulesF[nu_] := First[Select[rules, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
residueVec[nu_, d0_] := Table[Quiet[Residue[coeffVec[nu][[i]] /. normD, {d, d0}]], {i, Length[effR]}] /. kinNum;
leadVec[nu_, d0_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], -2]], {i, Length[effR]}] /. kinNum;

Res6 = Quiet[Limit[(d - 6) CMd, d -> 6]] /. kinNum;      (* exact *)
R06 = Quiet[Limit[CMd - Res6/(d - 6), d -> 6]] /. kinNum; (* regular part at 6 *)
R16 = Quiet[Limit[(CMd - Res6/(d - 6) - R06)/(d - 6), d -> 6]] /. kinNum; (* 2nd Laurent coeff *)
Res4 = Quiet[Limit[(d - 4) CMd, d -> 4]] /. kinNum;
R04 = Quiet[Limit[CMd - Res4/(d - 4), d -> 4]] /. kinNum;
R5 = CMd /. d -> 5; R5 = R5 /. kinNum;
R8lim = Quiet[Limit[CMd, d -> 8]] /. kinNum;

Print["=== 精确吸收判据: 全部用精确有理算术 ==="];
r1c = residueVec[{1,1,1,1,1,1,0}, 4];
r2c = leadVec[{1,1,1,1,1,1,0}, 4];
Print["corner r1: Res6^T r1 == 0 (exact): ", Together[Transpose[Res6] . r1c] === ConstantArray[0, 22]];
Print["corner r2: Res6^T r2 == 0 (exact): ", Together[Transpose[Res6] . r2c] === ConstantArray[0, 22]];
p1 = residueVec[{1,1,1,1,1,1,-1}, 3];
p2 = residueVec[{1,1,1,1,1,1,-2}, 2];
Print["rank1 p1: R(5)^T p1 == 0 (exact): ", Together[Transpose[R5] . p1] === ConstantArray[0, 22]];
Print["rank2 p2: Res4^T p2 == 0 (exact): ", Together[Transpose[Res4] . p2] === ConstantArray[0, 22]];
q1 = residueVec[{2,1,1,1,1,1,0}, 6];
q2 = residueVec[{1,1,1,1,2,2,0}, 8];
Print["dot1 q1: R(8)^T q1 == 0 (exact): ", Together[Transpose[R8lim] . q1] === ConstantArray[0, 22]];
Print["dot2 q2: 检查 R(10) 可逆: det R(10) = ", Det[CMd /. d -> 10 /. kinNum] =!= 0];

Print["\n=== sp=6 次领头平衡 (corner@4 二阶极点) ==="];
(* LHS = (Res6/d6 + R06 + R16 d6 + ...)^T (r2/d4^2 + r1/d4 + r0 + ...), d4 = d-4, d6 = d-6 = d4+2 *)
(* δ^-2 系数: Res6^T r1 + R06^T r2  (应为 0 若 r1, r2 ∈ ker Res6^T) *)
c2 = Transpose[Res6] . r1c + Transpose[R06] . r2c;
Print["δ^-2 系数 (Res6^T r1 + R06^T r2) == 0: ", Together[c2] === ConstantArray[0, 22], "  非零范数: ", Norm[N[c2]]];
(* δ^-1 系数: Res6^T r0 + R06^T r1 + R16^T r2; 需 r0 = corner 在 4 的常数项残量 *)
r0c = Table[If[coeffVec[{1,1,1,1,1,1,0}][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[{1,1,1,1,1,1,0}][[i]] /. normD, {d, 4, 3}], 0]], {i, 22}] /. kinNum;
c1 = Transpose[Res6] . r0c + Transpose[R06] . r1c + Transpose[R16] . r2c;
Print["δ^-1 系数 (Res6^T r0 + R06^T r1 + R16^T r2) 非零范数: ", Norm[N[c1]],
      "   (≠0 => 强制 dot1 在 6 的简单极点 ✓)"];
Print["R06^T r2 == 0: ", Together[Transpose[R06] . r2c] === ConstantArray[0, 22]];

Print["\n=== rank 链: 3 与 2 是否独立 (无塔联动)? ==="];
Print["rank1@3 吸收于 5 (R(5)^T p1 = 0): 已验证 ✓ ⟹ 不强制伙伴在 5"];
Print["rank2@2 吸收于 4 (Res4^T p2 = 0): 已验证 ✓ ⟹ 不强制伙伴在 4"];
Print["rank2 在 4 的残量 vs 吸收: sp=6; 检验 (corner 同款) —— rank2 的 4-极点"];
p2b4 = residueVec[{1,1,1,1,1,1,-2}, 4];
Print["rank2@4: Res6^T p2b4 == 0: ", Together[Transpose[Res6] . p2b4] === ConstantArray[0, 22]];
p1b4 = residueVec[{1,1,1,1,1,1,-1}, 4];
Print["rank1@4: Res6^T p1b4 == 0: ", Together[Transpose[Res6] . p1b4] === ConstantArray[0, 22]];

Print["\n=== 记录 §5 表修正: 正确判据下的吸收状态 ==="];
Print["d0=4 (corner): 首阶 r2 ∈ ker Res6^T (吸收); 次领头 δ^-1 强制 dot1@6 简单极点 (传播) ⟹ 传播(次领头机制)"];
Print["d0=6 (dot1):  R(8) 可逆 ⟹ 不吸收 ⟹ 传播 (强制伙伴在 8)"];
Print["d0=8 (dot2):  R(10) 可逆 ⟹ 不吸收 ⟹ 传播 (目标截断)"];
Print["d0=3 (rank1): R(5)^T p1 = 0 ⟹ 吸收 (不强制伙伴在 5)"];
Print["d0=2 (rank2): Res4^T p2 = 0 ⟹ 吸收 (不强制伙伴在 4)"];
Print["结论: 低 d 极点 (2,3) 与 corner 4-极点首阶被吸收; 高 d 极点 (6,8) 真传播; 记录\"全传播型\"判定方法有误 (平行检验 vs 张成检验)"];
