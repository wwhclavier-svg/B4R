(* sr212_orbits.wl — ±2 轨道内跨极点残量方向共线性检验 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
Get["sr212m3_drr8_v2.mx"];
Get["sr212_3m_highrank.mx"];
rulesA2 = rulesA;
c8[nu_List] := Module[{tgt = j[fam, Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[8, pos]]];
  expr = rulesA2[tgt];
  Table[Coefficient[expr, masters[[i]]], {i, 8}]];
resv[nu_, d0_] := Table[Quiet[Residue[(c8[nu] /. kinH)[[i]] /. normD, {d, d0}]], {i, 8}];

allNus = {{1,0,1,-3,1}, {1,-3,1,0,1}, {1,0,1,-4,1}, {1,-1,1,-3,1}, {1,-2,1,-2,1},
  {1,-3,1,-1,1}, {1,-4,1,0,1}, {1,0,1,-5,1}, {1,-1,1,-4,1}, {1,-2,1,-3,1},
  {1,-3,1,-2,1}, {1,-4,1,-1,1}, {1,-5,1,0,1}, {1,0,1,-6,1}, {1,-1,1,-5,1},
  {1,-2,1,-4,1}, {1,-3,1,-3,1}, {1,-4,1,-2,1}, {1,-5,1,-1,1}, {1,-6,1,0,1}};
poles = {0, 2/3, -2/3, -4/3, -2};

(* 每个 (目标, 极点) 的残量方向; 每个极点的代表方向 (第一个非零) *)
dirAt[nu_, d0_] := Module[{rv = resv[nu, d0]},
  If[AllTrue[rv, # === 0 &], $Failed, Normalize[N[rv]]]];
repDir = Association[];
Do[Do[nu = allNus[[k]];
    dv = dirAt[nu, p0];
    If[dv =!= $Failed && !KeyExistsQ[repDir, p0], repDir[p0] = dv],
    {k, Length[allNus]}],
  {p0, poles}];
Print["每个极点的代表残量方向 (第一个携带者):"];
Do[Print["  d0=", p0, ": ", N[repDir[p0]]], {p0, poles}];

cosD[a_, b_] := Abs[N[repDir[a]] . N[repDir[b]]];

Print["\n================================================================"];
Print["[1] 同目标跨极点方向 (rank5/6 同时有 0 与 -2; 2/3 与 -4/3)"];
Print["================================================================"];
Do[nu = nuL[[1]];
  c02 = Abs[N[dirAt[nu, 0]] . N[dirAt[nu, -2]]];
  c23 = Abs[N[dirAt[nu, 2/3]] . N[dirAt[nu, -4/3]]];
  Print["目标 ", ToString[nu], ": |cos(残量@0, 残量@-2)| = ", c02,
        "   |cos(残量@2/3, 残量@-4/3)| = ", c23],
  {nuL, {{{1,0,1,-5,1}}, {{1,-1,1,-4,1}}, {{1,0,1,-6,1}}, {{1,-2,1,-4,1}}, {{1,-3,1,-3,1}}}}];

Print["\n================================================================"];
Print["[2] 轨道内代表方向共线检验 (跨极点)"];
Print["================================================================"];
Print["轨道 A {-2, 0, 2}: |cos(v@-2, v@0)| = ", cosD[-2, 0]];
Print["轨道 B {-4/3, 2/3, 8/3}: |cos(v@-4/3, v@2/3)| = ", cosD[-4/3, 2/3]];
Print["轨道 C {-2/3, 4/3, 10/3}: v@-2/3 单独 (4/3、10/3 无残量)"];

Print["\n================================================================"];
Print["[3] 跨轨道方向 (应不同) 与核支撑对应"];
Print["================================================================"];
Print["|cos(v@0, v@2/3)| = ", cosD[0, 2/3], "   (不同轨道)"];
Print["|cos(v@0, v@-2/3)| = ", cosD[0, -2/3], "   (不同轨道)"];
Print["|cos(v@2/3, v@-2/3)| = ", cosD[2/3, -2/3], "   (不同轨道)"];
Print["|cos(v@-2, v@-4/3)| = ", cosD[-2, -4/3]];
(* 每个吸收极点 sp 的核向量, 与残量方向对比 *)
Get["sr212m3_drr8_v2.mx"];
CMd = CM /. normD;
Do[sp = spL[[1]];
  M0 = N[CMd /. d -> sp /. kinH, 40];
  If[!FreeQ[M0, Indeterminate | DirectedInfinity],
    M0 = N[Quiet[Limit[(d - sp) CMd, d -> sp]] /. kinH, 40]];
  K = NullSpace[Transpose[M0]];
  If[Length[K] > 0,
    Print["sp=", sp, " 核向量 w1 = ", N[K[[1]]],
      "  |cos(w1, v@", sp - 2, ")| = ",
      Abs[N[K[[1]]] . N[repDir[sp - 2]]]/(Norm[N[K[[1]]]] Norm[N[repDir[sp - 2]]]])],
  {spL, {{2}, {8/3}, {4/3}}}];
Print["\n结束"];
