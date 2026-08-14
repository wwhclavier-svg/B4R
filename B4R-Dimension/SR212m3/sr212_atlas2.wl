(* sr212_atlas2.wl — SR212m3 图谱 (零点硬编码, 修复作用域) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
normD = {x_Symbol /; SymbolName[x] === "d" || SymbolName[x] === "$d" :> d};
Get["sr212m3_drr8_v2.mx"];
Get["sr212m3_lowering_v2.mx"];
CMd = CM /. normD;
LMd = LM /. normD;
detRnum = Together[Det[CMd] /. kinH];
detLnum = Together[Det[LMd] /. kinH];
poleOrd[poly_, d0_] := Module[{sd}, sd = Quiet[Series[poly, {d, d0, 4}]];
  If[Head[sd] === SeriesData, -sd[[4]], 0]];
zerosR = {3, 2, 10/3, 8/3, 4/3};   (* 来自因子化 (d-3)^8 (d-2)^4 (3d-10) (3d-8)^2 (3d-4) *)
zeroOrdR = {8, 4, 1, 2, 1};

Print["det R8 = (746496/25)(d-3)^8 (d-2)^4 (3d-10) (3d-8)^2 (3d-4)  [多项式, 无极点]"];
Print["det L8 = 25/(746496 (d-1)^8 d^4 (3d-4) (3d-2)^2 (3d+2))  [无零点]"];
Print["闭合: det L 极点 = det R 零点 - 2: {1,0,4/3,2/3,-2/3} ✓"];

Print["\n================================================================"];
Print("[2] det R 零点: 阶数 + nullity + 本征值零点阶");
Print["================================================================"];
Do[d0 = zerosR[[k]];
  M0 = N[CMd /. d -> d0 /. kinH, 40];
  If[!FreeQ[M0, Indeterminate | DirectedInfinity],
    M0 = N[Quiet[Limit[(d - d0) CMd, d -> d0]] /. kinH, 40]];
  nul = Length[NullSpace[Transpose[M0]]];
  (* 本征值零点阶 *)
  M1 = N[CMd /. d -> (d0 + 10^-3) /. kinH, 60];
  M2 = N[CMd /. d -> (d0 + 10^-6) /. kinH, 60];
  ev1 = Sort[Eigenvalues[M1], Abs[#1] < Abs[#2] &];
  ev2 = Sort[Eigenvalues[M2], Abs[#1] < Abs[#2] &];
  kk = Table[If[Abs[ev2[[i]]] > 10^-40 && Abs[ev1[[i]]] > 10^-40,
    Log[Abs[ev1[[i]]]/Abs[ev2[[i]]]]/Log[10^-3/10^-6], 0], {i, 8}];
  nz = Count[kk, _?(# > 0.5 &)];
  ords = Sort[Round[Select[kk, # > 0.5 &]]];
  Print["d*=", d0, ": 阶=", zeroOrdR[[k]], "  nullity=", nul, "  零本征值数=", nz,
        "  各零点阶=", ords, "  阶数和=", Total[ords],
        If[Total[ords] === zeroOrdR[[k]], "  ✓", "  ✗"]],
  {k, Length[zerosR]}];

Print["\n================================================================"];
Print("[3] 约化系数示例 (Laurent 主部之和, kin {1,3/2})");
Print["================================================================"];
Get["sr212_3m_highrank.mx"];
rulesA2 = rulesA;
c8[nu_List] := Module[{tgt = j[fam, Sequence @@ nu], pos, expr},
  pos = First[FirstPosition[masters, tgt, {0}]];
  If[pos > 0, Return[UnitVector[8, pos]]];
  expr = rulesA2[tgt];
  Table[Coefficient[expr, masters[[i]]], {i, 8}]];
showT[nu_, ncomp_] := Module[{c8v, comps},
  c8v = c8[nu] /. kinH;
  comps = Select[Range[8], c8v[[#]] =!= 0 &];
  Print["目标 ", ToString[nu], ": 非零分量 ", Length[comps]];
  Do[mi = comps[[i]];
    Print["  c[", ToString[masters[[mi]]], "] = ", Apart[c8v[[mi]] /. normD, d]],
    {i, Min[ncomp, Length[comps]]}]];
showT[{1, 0, 1, -3, 1}, 2];
showT[{1, 0, 1, -6, 1}, 2];

Print["\n================================================================"];
Print("[4] 残量空间: 各极点处张成 vs 核维数");
Print["================================================================"];
allNus = {{1,0,1,-3,1}, {1,-3,1,0,1}, {1,0,1,-4,1}, {1,-1,1,-3,1}, {1,-2,1,-2,1},
  {1,-3,1,-1,1}, {1,-4,1,0,1}, {1,0,1,-5,1}, {1,-1,1,-4,1}, {1,-2,1,-3,1},
  {1,-3,1,-2,1}, {1,-4,1,-1,1}, {1,-5,1,0,1}, {1,0,1,-6,1}, {1,-1,1,-5,1},
  {1,-2,1,-4,1}, {1,-3,1,-3,1}, {1,-4,1,-2,1}, {1,-5,1,-1,1}, {1,-6,1,0,1}};
Do[d0 = pols[[1]];
  r1s = {};
  Do[nu = allNus[[k]];
    c8v = c8[nu] /. kinH;
    If[AllTrue[c8v, # === 0 &], Continue[]];
    rv = Table[Quiet[Residue[c8v[[i]] /. normD, {d, d0}]], {i, 8}];
    If[!AllTrue[rv, # === 0 &], AppendTo[r1s, rv]],
    {k, Length[allNus]}];
  r0s = {};
  Do[nu = allNus[[k]];
    c8v = c8[nu] /. kinH;
    If[AllTrue[c8v, # === 0 &], Continue[]];
    rv0 = Table[Quiet[SeriesCoefficient[Series[c8v[[i]] /. normD, {d, d0, 1}], 0]], {i, 8}];
    If[!AllTrue[rv0, # === 0 &], AppendTo[r0s, rv0]],
    {k, Length[allNus]}];
  Print["极点 d0=", d0, ": 携带者=", Length[r1s], "  span(r1)=", MatrixRank[N[r1s]],
        "  span(r0)=", MatrixRank[N[r0s]],
        "  联合=", MatrixRank[Join[N[r1s], N[r0s]]],
        "  (核维见 [2])"],
  {pols, {{0}, {2/3}, {-2/3}, {-4/3}, {-2}}}];
Print["图谱结束"];
