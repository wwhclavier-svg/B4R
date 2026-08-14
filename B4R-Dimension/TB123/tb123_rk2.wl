(* tb123_rk2.wl — 补算: [B] sp=4 修正 + rank3@1 极点阶/吸收 + R_0(4) 验证 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["tb123_poles2.mx"];
allR = rules;
Get["tb123_fracspan_rules.mx"];
allR = DeleteDuplicates[Join[allR, allRules]];
Get["tb123_rank34_rules.mx"];
allR = DeleteDuplicates[Join[allR, newRules]];
Get["tb123_drr.mx"];
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
CMd = CM /. normD;
rulesF[nu_] := First[Select[allR, Rest[List @@ #[[1]]] === nu &]][[2]];
coeffVec[nu_] := Table[Coefficient[rulesF[nu], effR[[i]]], {i, Length[effR]}];
lc[nu_, d0_, ord_] := Table[If[coeffVec[nu][[i]] === 0, 0,
  SeriesCoefficient[Series[coeffVec[nu][[i]] /. normD, {d, d0, 3}], ord]], {i, 22}] /. kinNum;
inKer[v_, M_] := Norm[N[M . v]] < 10^-6;

Print["[B-fix] sp=4 (元素极点 ∩ det 8 阶零点): R_0 用 Limit 法验证 + rank2@2"];
Res4 = Table[Quiet[Limit[(d - 4) CMd[[i, j]] /. kinNum, d -> 4]], {i, 22}, {j, 22}];
R04 = Table[Quiet[Limit[(CMd[[i, j]] - Res4[[i, j]]/(d - 4)) /. kinNum, d -> 4]], {i, 22}, {j, 22}];
Print["Res[R,4]: 秩 = ", MatrixRank[Res4], "  nullity(Res^T) = ", Length[NullSpace[Transpose[Res4]]]];
Print["R_0(4) (Limit法): 秩 = ", MatrixRank[R04], "  nullity(R_0^T) = ", Length[NullSpace[Transpose[R04]]]];
p2v = lc[{1,1,1,1,1,1,-2}, 2, -1];
Print["rank2@2 r1: ∈ ker Res^T? ", inKer[p2v, Transpose[Res4]],
      "   ∈ ker R_0^T? ", inKer[p2v, Transpose[R04]]];

Print["\n[C2] sp=6: corner@4 (已确认 r1,r2 ∈ ker Res^T, ∉ ker R_0^T=0)"];
Res6 = Table[Quiet[Limit[(d - 6) CMd[[i, j]] /. kinNum, d -> 6]], {i, 22}, {j, 22}];
R06 = Table[Quiet[Limit[(CMd[[i, j]] - Res6[[i, j]]/(d - 6)) /. kinNum, d -> 6]], {i, 22}, {j, 22}];
Print["R_0(6) (Limit法): nullity(R_0^T) = ", Length[NullSpace[Transpose[R06]]]];

Print["\n[A-fix] rank3@1 (sp=3, nullity 18): 极点阶 + 各阶吸收"];
r3v = rulesF[{1,1,1,1,1,1,-3}] /. kinNum;
sd = Quiet[Series[r3v /. normD, {d, 1, 3}]];
Print["rank3 在 d=1 的极点阶 = ", If[Head[sd] === SeriesData, -sd[[4]], 0]];
r2_3 = lc[{1,1,1,1,1,1,-3}, 1, -2];
r1_3 = lc[{1,1,1,1,1,1,-3}, 1, -1];
M3 = CMd /. d -> 3 /. kinNum;
Print["r2(leading) ∈ ker R(3)^T? ", inKer[r2_3, Transpose[M3]], "  (范数 ", Norm[N[Transpose[M3] . r2_3]], ")");
Print["r1(simple) ∈ ker R(3)^T? ", inKer[r1_3, Transpose[M3]], "  (范数 ", Norm[N[Transpose[M3] . r1_3]], ")");
Print["⟹ sp=3: 首阶(二阶)被吸收, 简单残量不吸收 ⟹ 次领头传播 (R'(3)^T r2 驱动)"];

Print["\n[F] 各 det 零点吸收贡献总结表 (R_0 vs Res)"];
Print["sp=8/3 (正则): R_0=R(8/3), ker 6, r1 ⊂ ker ✓");
Print["sp=10/3 (正则): R_0=R(10/3), ker 6, r1 ⊂ ker ✓");
Print["sp=5   (正则): R_0=R(5),   ker 3, r1 ⊂ ker ✓");
Print["sp=3   (正则): R_0=R(3),   ker 18, r2(leading) ⊂ ker ✓, r1 ∉ ker (次领头传播)");
Print["sp=4   (元素极点+零点): Res 秩3 核19 ⟹ r1 ⊂ ker Res^T ✓; R_0 核", 
      Length[NullSpace[Transpose[R04]]], " (零点贡献不在 R_0)");
Print["sp=6   (元素极点): Res 秩3 核19 ⟹ r1,r2 ⊂ ker Res^T ✓; R_0 可逆 (核 0)"];
Print["结束"];
