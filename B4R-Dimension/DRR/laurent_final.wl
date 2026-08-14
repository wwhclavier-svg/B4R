(* tri0 (M1=1,M2=2,M3=0), d=6 附近, e=(6-d)/2 的 Laurent *)
j111[e_] = Gamma[3 - (6 - 2 e)/2] (-1)^((6 - 2 e)/2 - 3) (2^((6 - 2 e)/2 - 2) - 1)/((6 - 2 e)/2 - 2) Gamma[(6 - 2 e)/2 - 2] Gamma[(6 - 2 e)/2 - 1]/Gamma[(6 - 2 e) - 3];
j110[e_] = Gamma[2 - (6 - 2 e)/2] Gamma[(6 - 2 e)/2 - 1]^2/Gamma[(6 - 2 e) - 2];
c111[e_] = -2 ((6 - 2 e) - 4)/((6 - 2 e) - 6);
c110[e_] = -2 ((6 - 2 e) - 3) ((6 - 2 e) - 4)/((6 - 2 e) - 6);

Print["j111(6-2e) = ", Series[j111[e], {e, 0, 1}]];
Print["j110(6-2e) = ", Series[j110[e], {e, 0, 1}]];
Print["c111(6-2e) = ", Series[c111[e], {e, 0, 1}]];
Print["c110(6-2e) = ", Series[c110[e], {e, 0, 1}]];
combo = Series[c111[e] j111[e] + c110[e] j110[e], {e, 0, 1}];
Print["\nj211 = c111 j111 + c110 j110 = ", Simplify[combo]];
Print["  eps^-2: ", Coefficient[combo, e, -2], "   (精确 0, 主极点抵消)"];
Print["  eps^-1: ", N[Coefficient[combo, e, -1], 12], "   = (1-Log[4]) - I*Pi"];
Print["  eps^0 : ", N[Coefficient[combo, e, 0], 8]];
