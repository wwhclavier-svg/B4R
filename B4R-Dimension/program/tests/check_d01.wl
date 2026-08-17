(* check_d01.wl - d0=1 携带者的 r1@1 吸收归属 (sp=3), 决定 -1/-3 链终点 *)
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
dR = Symbol["d"];
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
R22k = Together /@ (R22 /. kinNum);
coeffV[nu_List] := Module[{tgt = FIDev`FIIBP`"j"["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[Length[effM22], pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];
resV[nu_, p_, ord_] := Together[
  Table[Quiet[SeriesCoefficient[coeffV[nu][[i]], {dR, p, ord}]], {i, 22}] /. kinNum];
R3 = Table[Quiet[Limit[R22k[[i, j]], dR -> 3]], {i, 22}, {j, 22}];
str = "";
(* 找 d0=1 携带者 *)
allNu = Map[Rest[List @@ #] &, Keys[rulesB]];
Do[
  nu = allNu[[k]];
  r1 = resV[nu, 1, -1];
  If[Norm[r1] > 0,
    abs = AllTrue[Flatten[Together[r1 . R3]], # === 0 &];
    str = str <> ToString[nu] <> "  r1@1 吸收@3? " <> If[abs, "YES", "NO"] <> "  |r1|=" <>
      ToString[N[Norm[r1], 4]] <> "\n"],
  {k, Length[allNu]}];
Export["/root/sr212_stage0/tb123run/check_d01.txt", str, "Text"];
Print[str];
