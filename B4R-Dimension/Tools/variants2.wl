(* variants2.wl — 系统测试 CM 方向约定 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
SetTopology["SR212m3", Association[
  "Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p},
  "Propagators" -> {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, (l1 + l2 + p)^2 - msq},
  "MomCons" -> {}, "Replacements" -> {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}]];
top = Topology["SR212m3"];
kin = {msq -> 1, s -> 3/2};
Get["../SR212m3/sr212_3m_isp_rules_v3.mx"]; rules3 = rulesA; mast3 = mast; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_isp_rules_v4.mx"]; rules4 = rulesA; mast4 = mast; Clear[rulesA, mast, targets];
Get["../SR212m3/sr212_3m_drr8.mx"];
norm = {x_Symbol /; SymbolName[x] === "d" :> d};
CMk = (CM /. norm) /. kin; Clear[CM];
m8 = {j["SR212m3",1,0,1,0,0], j["SR212m3",1,1,1,0,0], j["SR212m3",0,1,0,1,1], j["SR212m3",0,1,-1,1,1],
      j["SR212m3",1,0,1,0,1], j["SR212m3",1,-1,1,-1,1], j["SR212m3",1,1,1,1,0], j["SR212m3",1,1,1,1,1]};
posOf[m_] := First[FirstPosition[m8, m, 0]];
coeffVec[nu_List] := Module[{tgt = j["SR212m3", Sequence @@ nu], expr, v = ConstantArray[0, 8], src},
  Which[KeyExistsQ[rules3, tgt], src = {rules3, mast3},
        KeyExistsQ[rules4, tgt], src = {rules4, mast4},
        True, Return[$Missing[nu]]];
  expr = src[[1]][tgt];
  Do[pp = posOf[m]; If[pp > 0, v[[pp]] = Coefficient[expr, m]], {m, src[[2]]}];
  v /. kin /. $d -> d
];
{prefR, rulesR} = RaisingDRR[top];
nu0 = {1, -2, 1, 0, 1};
nSub = Table[Symbol["FIDev`FIDRR`Private`n"][i] -> nu0[[i]], {i, 5}];
terms = Table[kc = (mon[[1]] /. nSub) /. kin;
  If[kc =!= 0, {kc, nu0 + mon[[2]]}, Nothing], {mon, rulesR}];
c0 = coeffVec[nu0];
sumC = Sum[t[[1]] coeffVec[t[[2]]], {t, terms}];

(* 两个补丁版本 *)
Rp1 = CMk; Rp1[[1]] = UnitVector[8, 1] (d-2)^2/(4 msq^2) /. kin;   (* M1(d-2) = p1 M1(d) *)
Rp2 = CMk; Rp2[[1]] = UnitVector[8, 1] (4 msq^2/d^2) /. kin;      (* M1(d) = p2 M1(d-2) *)

test[name_, expr_] := Print[name, " : ", Together[expr] === ConstantArray[0, 8]];

(* (d) c(d) = [Σk c(d-2)] . CM(d),  patch p1 *)
test["(d)  c0(d) - sumC(d-2).R(d)      ", c0 - (sumC /. d -> d-2) . Rp1];
(* (dT) 列形式: c(d) = CM(d)^T ... 不适用行向量; 试 c0 - R^T.sumC(d-2) *)
test["(dT) c0(d) - R(d)^T.sumC(d-2)    ", c0 - Transpose[Rp1] . (sumC /. d -> d-2)];
(* (e) c(d).CM(d) = Σk c(d-2), patch p2 *)
test["(e)  c0(d).R(d) - sumC(d-2)      ", c0 . Rp2 - (sumC /. d -> d-2)];
(* (eT) *)
test["(eT) R(d).c0(d) - sumC(d-2)      ", Rp2 . c0 - (sumC /. d -> d-2)];
(* (f) c0(d) = R(d).sumC(d-2), patch p2 *)
test["(f)  c0(d) - R(d).sumC(d-2)      ", c0 - Rp2 . (sumC /. d -> d-2)];
(* (g) c0(d) = sumC(d-2).R(d), patch p2 *)
test["(g)  c0(d) - sumC(d-2).R(d)      ", c0 - (sumC /. d -> d-2) . Rp2];
(* (h) c0(d) = sumC(d+2).R(d+2), patch p2 — 全上移 *)
test["(h)  c0(d) - sumC(d+2).R(d+2)    ", c0 - (sumC /. d -> d+2) . (Rp2 /. d -> d+2)];
(* (i) c0(d).R(d+2) = sumC(d+2) etc. *)
test["(i)  c0(d).R(d+2) - sumC(d+2)    ", c0 . (Rp1 /. d -> d+2) - (sumC /. d -> d+2)];
Print["DONE"];
