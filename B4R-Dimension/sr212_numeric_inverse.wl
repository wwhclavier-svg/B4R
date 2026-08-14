(* 数值核对各对角块互逆 (msq=1, s=3/2, 多个 d 点) *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
Get["sr212_lowering_drr.mx"];
Ld = (LM /. FIDev`FIDRR`Private`d -> d) /. {msq -> 1, s -> 3/2};
Get["sr212_raising_subgraph2.mx"];
Cd = CdNew /. {msq -> 1, s -> 3/2};
Cd[[1,1]] = (d - 2)^2/4;   (* 解析 tadpole^2 *)

blocks = {{1,1,"{M1} tad^2"}, {3,4,"{M3,M4} tri"}, {5,6,"{M5,M6} sun"}, {8,8,"{M8} full"}};
Do[
  d0 = dv;
  Do[
    idx = blocks[[b, {1,2}]];
    Cb = N[Cd[[idx, idx]] /. d -> d0 + 2];
    Lb = N[Ld[[idx, idx]] /. d -> d0];
    diff = Cb . Lb - IdentityMatrix[Length[idx]];
    Print["d=", d0, "  ", blocks[[b,3]], ":  ||C(d+2)L(d)-I|| = ", N[Max[Abs[diff]]]],
    {b, Length[blocks]}];
  Print[],
  {dv, {5, 6, 7, 11/2, 13/2}}];
Print["DONE"];
