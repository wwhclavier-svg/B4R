(* kappa0_analysis.wl — kappa=1/d 无穷远结构: 齐次解? R0/L0 可逆性 + 首项递归验证 *)
(* 2026-08-14: 用户问题 — L 的 kappa-零点与 c 的 kappa-极点能否递归消除产生齐次解 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];

fam = "SR212m3";
kinH = {msq -> 1, s -> 3/2};
masters = {j[fam,1,0,1,0,0], j[fam,1,1,1,0,0], j[fam,0,1,0,1,1], j[fam,0,1,-1,1,1],
  j[fam,1,0,1,0,1], j[fam,1,-1,1,-1,1], j[fam,1,1,1,1,0], j[fam,1,1,1,1,1]};

Get["../SR212m3/sr212m3_drr8_v2.mx"];      (* {CM, masters, effR, drR} *)
Get["../SR212m3/sr212m3_lowering_v2.mx"];  (* {LM, masters, effL, drL} *)
cmk = CM /. kinH; lmk = LM /. kinH;

Print["### [A] leading-order matrices at kappa=0 (SR212m3, kin {1,3/2}) ###"];
q = 2;  (* uniform scaling: R ~ d^2 *)
big = 10.0^9;
Rbig = cmk /. d -> big;
R0num = Rbig/big^2;
Lbig = lmk /. d -> big;
L0num = Lbig*big^2;
Print["  R0 = lim R/d^2: det = ", Det[R0num], "  (invertible? ", Abs[Det[R0num]] > 10^-3, ")"];
Print["  L0 = lim d^2 L: det = ", Det[L0num], "  (invertible? ", Abs[Det[L0num]] > 10^-3, ")"];
Print["  L0 * R0 - I (max abs): ", Max[Abs[L0num . R0num - IdentityMatrix[8]]]];
Print["  nullity(R0^T): ", Length[NullSpace[Transpose[R0num]]],
  "   nullity(L0): ", Length[NullSpace[L0num]]];
(* 精确: 用 Series 提取首项 *)
Print["  R0[1,1] (exact) = ", Limit[cmk[[1,1]]/d^2, d -> Infinity]];

Print["### [B] leading growth vector r of c (dot=3 target {4,0,1,-3,1}) ###"];
Get["../SR212m3/sr212_3m_highdotrank.mx"];
hr = rulesA; Clear[rulesA, mast, effM];
nu0 = {4, 0, 1, -3, 1};
c8 = Table[Together[Coefficient[hr[j[fam, Sequence @@ nu0]], m]], {m, masters}] /. kinH /. $d -> d;
r = Table[Limit[c8[[i]]/d^3, d -> Infinity], {i, 8}];
Print["  leading vector r (coeff of d^3): ", ToString[N[r, 6], InputForm]];
Print["  ||r|| = ", Norm[r]];
Print["  R0^T . r = ", ToString[N[Transpose[R0num] . r, 6], InputForm],
  "  -> 非零? ", Norm[Transpose[R0num] . r] > 10^-3,
  "  (有限极点情形应=0 才为齐次; 非零 => 增长是被源决定的) "];
Print["  L0 . r = ", ToString[N[L0num . r, 6], InputForm],
  "  -> 非零? ", Norm[L0num . r] > 10^-3];

Print["### [C] 首阶标度平衡 (kappa 极点递归消除): c(d+2).L(d) ~ d^(dot-2) ###"];
Do[
  d0 = 10.0^6;
  lhs = (c8 /. d -> d0 + 2) . (lmk /. d -> d0);
  Print["  d=", d0, ": ||c(d+2).L(d)|| = ", Norm[lhs], "  vs d^(dot-2) = ", d0^1,
    "  比值~常数? ", Abs[Norm[lhs]/d0]],
  {d0, {10.0^6, 10.0^8}}];
Print["  (c 的 kappa-极点阶 dot=3, L 的 kappa-零点阶 2 per entry => 乘积 kappa^(2-3)=kappa^-1 即 d^1)"];

Print("### [D] TRI (1L, q=1) 对照 ###");
Get["../TRI/tri_drr_close.mx"];
RbigT = Cd /. d -> big; LbigT = Ld /. d -> big;
R0T = RbigT/big; L0T = LbigT*big;
Print["  TRI: R0 = lim R/d: det = ", Det[R0T], "  L0 = lim d L: det = ", Det[L0T]];
Print["  nullity(R0^T): ", Length[NullSpace[Transpose[R0T]]],
  "  nullity(L0): ", Length[NullSpace[L0T]]];

Print["DONE"];
