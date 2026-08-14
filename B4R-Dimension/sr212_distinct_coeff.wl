(* 不等质量 sunrise (SR212): 得到 j[1,-3,1,0,1] 的约化系数 *)
Off[General::shdw];
$FIDevRoot = "/home/ykm/work-knowledge/Projects/FIDev";
Get[FileNameJoin[{$FIDevRoot, "FIDev.wl"}]];
RegisterAllFamilies[];

(* SR212: 传播子 {1,3,5}=sunrise (m1,m3,m5 不等), {2,4}=ISP *)
num = {m1 -> 1, m2 -> 4, m3 -> 2, m4 -> 5, m5 -> 3, s -> 3/2};
top = Topology["SR212", num];

fam = "SR212";
targets = {j[fam, 1, -3, 1, 0, 1], j[fam, 1, 0, 1, -3, 1], j[fam, 1, -2, 1, -1, 1], j[fam, 1, -1, 1, -2, 1]};
masters = {j[fam, 1, 0, 1, 0, 0], j[fam, 1, 0, 1, 0, 1], j[fam, 1, -1, 1, -1, 1]};

res = BladeReduce[top, targets, masters, "Numeric" -> num];
If[!AssociationQ[res] || !KeyExistsQ[res,"Rules"], Print["FAIL: ", res]; Quit[]];
rulesA = Association[res["Rules"]];
Print["Masters: ", res["Masters"]];
Print["--- 系数 (因子化) ---"];
Do[
  expr = rulesA[t];
  Print["目标 ", ToString[Rest[List@@t]], " :"];
  Do[
    c = Together[Coefficient[expr, m]];
    If[c =!= 0,
      Print["   -> M", ToString[Rest[List@@m]], "  = ", ToString[Factor[c], InputForm]];
    ],
    {m, masters}];
  Print[],
  {t, targets}];
DumpSave["sr212_distinct_coeff.mx", {rulesA, masters, targets, num}];
Print["Saved sr212_distinct_coeff.mx"];
