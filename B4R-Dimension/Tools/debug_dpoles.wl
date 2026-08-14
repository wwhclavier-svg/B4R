(* debug_dpoles.wl — 诊断 dPoles 为何返回空 *)
Get["Common.wl"];
Get["../TB123/tb123_poles.mx"];
Print["targets: ", Length[targets], " rules: ", Length[rules]];


t = targets[[1]];
rule = Select[rules, #[[1]] === t &];
Print["rule found: ", Length[rule]];
expr = rule[[1,2]];
Print["expr head: ", Head[expr]];
ap = Together[expr /. normD];
Print["Together ok, head: ", Head[ap]];
den = Denominator[ap];
Print["den: ", den];
Print["den head: ", Head[den]];
fl = FactorList[den];
Print["FactorList: ", fl];
Print["FreeQ[den,d]: ", FreeQ[den, d]];
Print["PolynomialQ[den,d]: ", PolynomialQ[den, d]];
