(* sr212_highdotrank_analyze.wl — corrected pole/multiplicity + infinity-degree analysis *)
(* Reads sr212_3m_highdotrank.mx (96 targets, dot 3-4 x rank 3-6, 8-master basis) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};

Get["sr212_3m_highdotrank.mx"];   (* {rulesA, masters, targets, effM} *)
hr = rulesA; Clear[rulesA, mast, effM];
Print["loaded ", Length[hr], " rules; targets: ", Length[targets]];

(* pole positions with multiplicities from a rational function in d *)
poleInfo[c_] := Module[{tc, fl, out = {}, fac, mult, root, sol, k},
  tc = Together[c];
  If[tc === 0, Return[{}]];
  fl = FactorList[Denominator[tc]];
  Do[
    fac = fl[[i, 1]]; mult = fl[[i, 2]];
    If[FreeQ[fac, d], Continue[]];
    If[Exponent[fac, d] == 1,
      root = -Coefficient[fac, d, 0]/Coefficient[fac, d, 1];
      If[NumericQ[root], AppendTo[out, {root, mult}]],
      sol = Quiet[NSolve[fac == 0, d, WorkingPrecision -> 20]];
      Do[AppendTo[out, {(d /. sol[[k]]), mult}], {k, Length[sol]}]],
    {i, Length[fl]}];
  Sort[out]];

infOrder[c_] := Module[{tc}, tc = Together[c];
  If[tc === 0, -Infinity, Exponent[Numerator[tc], d] - Exponent[Denominator[tc], d]]];

known = {0, 2/3, -2/3, -4/3, -2};
cnt = <||>;

Print["### corrected pole table: target | dot | rank | poles(positions x mult) ###"];
Do[
  tg = tg0;
  idx = Rest[List @@ tg];
  dot = (idx[[1]] - 1) + (idx[[3]] - 1) + (idx[[5]] - 1);
  rank = Abs[idx[[2]]] + Abs[idx[[4]]];
  c8 = Table[Together[Coefficient[hr[tg], m]], {m, masters}] /. kinH /. $d -> d;
  pis = Flatten[poleInfo /@ c8, 1];
  pis = DeleteDuplicates[pis];
  Do[
    If[KeyExistsQ[cnt, pi[[1]]], cnt[pi[[1]]] = cnt[pi[[1]]] + 1, cnt[pi[[1]]] = 1],
    {pi, pis}];
  Print["  ", ToString[idx, InputForm], "  dot=", dot, " rank=", rank,
    "  poles: ", If[pis === {}, "-", ToString[pis, InputForm]]],
  {tg0, targets}];

Print["### pole-position frequency across ", Length[targets], " targets ###"];
Print[KeySort[cnt]];

Print["### infinity degree (kappa=1/d pole order) of c_M1, c_M5, c_M6 vs dot, rank ###"];
dat = {};
Do[
  tg = tg0;
  idx = Rest[List @@ tg];
  dot = (idx[[1]] - 1) + (idx[[3]] - 1) + (idx[[5]] - 1);
  rank = Abs[idx[[2]]] + Abs[idx[[4]]];
  c8 = Table[Together[Coefficient[hr[tg], m]], {m, masters}] /. kinH /. $d -> d;
  infs = infOrder /@ c8[[{1, 5, 6}]];
  AppendTo[dat, {dot, rank, infs}],
  {tg0, targets}];
g = GroupBy[dat, {#[[1]], #[[2]]} &, #[[All, 3]] &];
Do[
  Print["  dot=", k[[1]], " rank=", k[[2]], "  deg(cM1,cM5,cM6) distinct: ",
    ToString[DeleteDuplicates[g[k]], InputForm]],
  {k, Sort[Keys[g]]}];

(* S4 rule check on one example *)
idx0 = {4, -6, 1, 0, 1};
c8x = Table[Together[Coefficient[hr[j[fam, Sequence @@ idx0]], m]], {m, masters}] /. kinH /. $d -> d;
Print["### S4 rule check: target {4,-6,1,0,1}: measured deg = ",
  ToString[infOrder /@ c8x[[{1, 5, 6}]], InputForm],
  "; signed |nu| = ", Total[idx0], " (|nu_M1|=2 -> rule predicts ",
  Total[idx0] - 2, "); abs |nu| = ", Total[Abs[idx0]]];
Print["DONE"];
