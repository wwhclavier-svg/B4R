(* 比较各对角块的极点/零点, 注意平移 R(d)L(d-2)=I *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

zerosPoly[p_, d_] := DeleteDuplicates[Sort[d /. Solve[p == 0, d]]];
polesPoly[p_, d_] := DeleteDuplicates[Sort[d /. Solve[Denominator[Together[p]] == 0, d]]];

(* 块行列式 (R=raising C, L=lowering) *)
R11 = (d-2)^2/4;  L11 = 4/d^2;
R34 = -12(d-3)(d-2)^2(3d-8)(18d-65)/(d-4);
L34 = -(d-2)/(72(d-1)^2 d (3d-4)(3d-2));
R56 = -8(d-3)(3d-4)(9d^2-30d+19)/75;
L56 = -25/(8(d-1)^2(3d-2)(3d+2));
R88 = -10(d-5)(d-4);
L88 = -1/6/((d-2)(d-1));

checkBlock[name_, R_, L_] := Module[{Rz, Rp, Lz, Lp, LzShift, LpShift},
  Rz = zerosPoly[Numerator[Together[R]], d];
  Rp = polesPoly[R, d];
  Lz = zerosPoly[Numerator[Together[L]], d];
  Lp = polesPoly[L, d];
  (* L(d-2): 零点/极点整体 +2 *)
  LzShift = Sort[d + 2 /. {d -> #} & /@ Lz];
  LpShift = Sort[d + 2 /. {d -> #} & /@ Lp];
  Print["\n=== ", name, " ==="];
  Print["  det(R) 零点 = ", Rz, "   极点 = ", Rp];
  Print["  det(L) 零点 = ", Lz, "   极点 = ", Lp];
  Print["  det(L(d-2)) 零点 = ", LzShift, "   极点 = ", LpShift];
  Print["  对应检查 (R 极点 = L(d-2) 零点): ", 
    If[Sort[Rp] === Sort[LzShift], "✓", "✗  R极点=" <> ToString[Rp] <> " vs L零点(shift)=" <> ToString[LzShift]]];
  Print["  对应检查 (R 零点 = L(d-2) 极点): ",
    If[Sort[Rz] === Sort[LpShift], "✓", "✗  R零点=" <> ToString[Rz] <> " vs L极点(shift)=" <> ToString[LpShift]]];
];

checkBlock["{M1} tadpole^2", R11, L11];
checkBlock["{M3,M4} triangle", R34, L34];
checkBlock["{M5,M6} sunrise", R56, L56];
checkBlock["{M8} full-corner", R88, L88];
Print["\nDONE"];
