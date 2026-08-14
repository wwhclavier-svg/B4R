(* tri0_verify.wl — tri0 (1圈三角) 上的恒等式验证 *)
(* 恒等式: c_ν(d-2).R(d) = Σ_i n_i c_{ν+e_i}(d),  U = x1+x2+x3 (1圈图论 U 无歧义) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
topN = Topology["tri0", {M1 -> 1, M2 -> 2, M3 -> 0}];
masters = {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]};
seeds = {{1,1,1}, {1,1,0}, {1,0,1}};

(* 1. raising CMatrix (Blade) *)
dr = DimensionalRecurrence[topN, "tri0", masters, seeds, Direction -> "Raising", Method -> "Blade"];
CM = dr["CMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};
effM = dr["BladeMasters"];
Print["CMatrix = ", MatrixForm[Factor[CM]]];
Print["effM = ", effM];

(* 2. Blade 约化 dot-1 与 dot-2 目标 *)
targets = {j["tri0",2,1,1], j["tri0",1,2,1], j["tri0",1,1,2],
           j["tri0",3,1,1], j["tri0",2,2,1], j["tri0",2,1,2],
           j["tri0",1,3,1], j["tri0",1,2,2], j["tri0",1,1,3]};
res = BladeReduce[topN, targets, masters, "Numeric" -> {M1 -> 1, M2 -> 2, M3 -> 0}];
rules = Association[res["Rules"]];
bm = res["Masters"];
Print["Blade masters: ", bm];
cvec[nu_List] := Module[{expr = rules[j["tri0", Sequence @@ nu]]},
  Table[Together[Coefficient[expr, m]], {m, bm}] /. $d -> d
];

(* 3. 恒等式 (masters 顺序: 注意 effM/bm 与 masters 顺序对齐) *)
(* 统一用 bm 作为列基; CM 列对应 effM *)
pos = Table[First[FirstPosition[bm, m]], {m, effM}];  (* effM 在 bm 中的位置 *)
testNu[nu0_] := Module[{terms, c0, sumC, va},
  terms = Table[{nu0[[i]], nu0 + UnitVector[3, i]}, {i, 3}];
  c0 = cvec[nu0][[pos]];   (* 按 effM 顺序 *)
  sumC = Sum[t[[1]] cvec[t[[2]]][[pos]], {t, terms}];
  va = Together[(c0 /. d -> d - 2) . CM - sumC];
  Print["target ", nu0, ": identity holds? ", va === {0, 0, 0},
        If[va =!= {0,0,0}, "  diff = " <> ToString[Factor[va]], ""]]
];
testNu[{2, 1, 1}];
testNu[{1, 2, 1}];
testNu[{1, 1, 2}];
Print["DONE"];
