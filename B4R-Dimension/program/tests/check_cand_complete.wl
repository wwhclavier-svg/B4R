(* check_cand_complete.wl - Q1: 候选极点集是否覆盖所有 Blade 解出的极点 *)
Get["/root/blade/Blade.wl"];
Get["/mnt/h/work/Projects/B4R/B4R-Dimension/Common/B4RCommon.wl"];
Off[General::shdw];
fam = "TB123";
kinNum = {s -> 3, s1 -> 2, s2 -> 4};
dR = Symbol["d"];
Get["/root/sr212_stage0/sr212_tb123_R15.mx"];
R22 = R15;
Get["/root/sr212_stage0/sr212_tb123_effM22.mx"];
Get["/root/sr212_stage0/sr212_tb123_rules22x.mx"];
nm = Length[effM22];
coeffV[nu_List] := Module[{tgt = FIDev`FIIBP`"j"["TB123", Sequence @@ nu], pos},
  pos = First[FirstPosition[effM22, tgt, {0}]];
  If[pos > 0, Return[UnitVector[nm, pos]]];
  If[!KeyExistsQ[rulesB, tgt], Return[$Missing[nu]]];
  Table[Together[Coefficient[rulesB[tgt], m]], {m, effM22}]];
R22k = Together /@ (R22 /. kinNum);
detR = Factor[Det[R22 /. kinNum]];
numZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Numerator[Together[detR]] == 0, dR]}]], NumericQ];
denZ = Select[DeleteDuplicates[Flatten[{dR /. Solve[Denominator[Together[detR]] == 0, dR]}]], NumericQ];
elemP = Select[DeleteDuplicates[Flatten[Table[
  Quiet[dR /. Solve[Denominator[R22k[[i, j]]] == 0, dR]], {i, nm}, {j, nm}]]], NumericQ];
Sset = Sort[Union[numZ, denZ, elemP]];
dRmin = Min[numZ]; dLmax = Max[denZ] - 2;
candPoles[nu_] := Module[{r, dot, lo, hi, sh},
  r = -nu[[7]]; dot = Total[Max[#, 0] & /@ (nu[[1 ;; 6]] - 1)];
  lo = dRmin - 2 r; hi = dLmax + 2 dot;
  sh = DeleteDuplicates[Flatten[Table[Sset + 2 kk, {kk, -30, 30}]]];
  Sort[Select[sh, lo <= # <= hi &]]];
(* 实际极点 *)
actualPoles[nu_] := Module[{cv = coeffV[nu], poles},
  If[!VectorQ[cv], Return[{}]];
  poles = DeleteDuplicates[Flatten[Table[
    Quiet[dR /. Solve[Denominator[Together[cv[[i]] /. kinNum]] == 0, dR]], {i, nm}]]];
  Sort[Select[poles, NumericQ]]];

(* 检查所有 87 目标 *)
allT = Map[Rest[List @@ #] &, Keys[rulesB]];
nMiss = 0;
missList = {};
Do[
  nu = allT[[k]];
  ap = actualPoles[nu];
  cp = candPoles[nu];
  miss = Complement[ap, cp];
  If[Length[miss] > 0, nMiss++; AppendTo[missList, {nu, ap, miss}]],
  {k, Length[allT]}];
Print["总目标数: ", Length[allT]];
Print["候选集未覆盖实际极点的目标数: ", nMiss];
If[nMiss > 0, Do[Print["  ", ToString[m[[1]]], " 实际 ", m[[2]], " 缺 ", m[[3]]], {m, missList}]];
