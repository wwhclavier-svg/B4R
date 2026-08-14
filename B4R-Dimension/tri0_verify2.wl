(* tri0_verify2.wl — tri0 恒等式验证 v2: 含 prefactor, master 对照 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
topN = Topology["tri0", {M1 -> 1, M2 -> 2, M3 -> 0}];
masters = {j["tri0", 1, 1, 1], j["tri0", 1, 1, 0], j["tri0", 1, 0, 1]};
seeds = {{1,1,1}, {1,1,0}, {1,0,1}};
dr = DimensionalRecurrence[topN, "tri0", masters, seeds, Direction -> "Raising", Method -> "Blade"];
CM = dr["CMatrix"] /. {x_Symbol /; SymbolName[x] === "d" :> d};

targets = {j["tri0",2,1,1], j["tri0",1,2,1], j["tri0",1,1,2],
           j["tri0",3,1,1], j["tri0",2,2,1], j["tri0",2,1,2],
           j["tri0",1,3,1], j["tri0",1,2,2], j["tri0",1,1,3],
           j["tri0",2,1,0], j["tri0",1,2,0]};
res = BladeReduce[topN, targets, masters, "Numeric" -> {M1 -> 1, M2 -> 2, M3 -> 0}];
rules = Association[res["Rules"]];
bm = res["Masters"];
cvec[nu_List] := Table[Together[Coefficient[rules[j["tri0", Sequence @@ nu]], m]], {m, bm}] /. $d -> d;

(* 用 FIDev 的 RaisingDRR 规则 (含 prefactor 与单项式系数) *)
{prefR, rulesR} = RaisingDRR[topN];
Print["prefR(d) = ", prefR[d]];
Print["rulesR = ", rulesR];
nSub0[nu0_] := Table[Symbol["FIDev`FIDRR`Private`n"][i] -> nu0[[i]], {i, 3}];
termsOf[nu0_] := Table[
  kc = (mon[[1]] /. nSub0[nu0]) /. {M1 -> 1, M2 -> 2, M3 -> 0};
  If[kc =!= 0, {prefR[d] * kc, nu0 + mon[[2]]}, Nothing],
  {mon, rulesR}];

testNu[nu0_, c0_] := Module[{terms, sumC, va},
  terms = termsOf[nu0];
  sumC = Sum[t[[1]] cvec[t[[2]]], {t, terms}];
  va = Together[(c0 /. d -> d - 2) . CM - sumC];
  Print["target ", nu0, ": holds? ", va === {0, 0, 0}, If[va =!= {0,0,0}, "   diff = " <> ToString[Factor[va]], ""]]
];
(* master 对照: c = 单位向量 *)
testNu[{1, 1, 1}, {1, 0, 0}];
testNu[{1, 1, 0}, {0, 1, 0}];
(* dot-1 目标 *)
testNu[{2, 1, 1}, cvec[{2, 1, 1}]];
testNu[{1, 2, 1}, cvec[{1, 2, 1}]];
testNu[{1, 1, 2}, cvec[{1, 1, 2}]];
Print["DONE"];
