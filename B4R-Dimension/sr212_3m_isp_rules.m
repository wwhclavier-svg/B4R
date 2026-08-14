rulesA = Association[res["Rules"]]
 
res = BladeReduce[$Failed, {j["SR212m3", 1, -1, 1, 0, 1], 
      j["SR212m3", 1, 0, 1, -1, 1], j["SR212m3", 1, -1, 1, -1, 1], 
      j["SR212m3", 1, -2, 1, 0, 1], j["SR212m3", 1, 0, 1, -2, 1], 
      j["SR212m3", 2, -1, 1, 0, 1], j["SR212m3", 2, 0, 1, -1, 1], 
      j["SR212m3", 1, -1, 2, 0, 1], j["SR212m3", 1, 0, 2, -1, 1], 
      j["SR212m3", 1, -1, 1, 0, 2], j["SR212m3", 1, 0, 1, -1, 2], 
      j["SR212m3", 2, -1, 1, -1, 1], j["SR212m3", 2, -2, 1, 0, 1], 
      j["SR212m3", 1, -1, 2, -1, 1], j["SR212m3", 1, -2, 2, 0, 1]}]
 
BladeReduce[FIDev`FIIBP`Private`top_, FIDev`FIIBP`Private`targets:_List | _j, 
      FIDev`FIIBP`Private`masters_List, FIDev`FIIBP`Private`opts:
       OptionsPattern[]] /; TopologyObjectQ[FIDev`FIIBP`Private`top] := 
    Module[{FIDev`FIIBP`Private`numeric, FIDev`FIIBP`Private`cut, 
      FIDev`FIIBP`Private`prefMI, FIDev`FIIBP`Private`verbose, 
      FIDev`FIIBP`Private`pd, FIDev`FIIBP`Private`lm, FIDev`FIIBP`Private`em, 
      FIDev`FIIBP`Private`mc, FIDev`FIIBP`Private`sp, FIDev`FIIBP`Private`tp, 
      FIDev`FIIBP`Private`fam, FIDev`FIIBP`Private`epsBlade, 
      FIDev`FIIBP`Private`famSym, FIDev`FIIBP`Private`blTargets, 
      FIDev`FIIBP`Private`blMasters, FIDev`FIIBP`Private`blKey, 
      FIDev`FIIBP`Private`blRes, FIDev`FIIBP`Private`effMasters, 
      FIDev`FIIBP`Private`rules, FIDev`FIIBP`Private`conv, 
      FIDev`FIIBP`Private`famName}, If[ !FIDev`FIIBP`Private`loadBlade[], 
       Message[BladeReduce::noblade]; Return[$Failed]]; 
      FIDev`FIIBP`Private`numeric = OptionValue["Numeric"]; 
      FIDev`FIIBP`Private`cut = OptionValue["Cut"]; 
      FIDev`FIIBP`Private`prefMI = OptionValue["PreferredMI"]; 
      FIDev`FIIBP`Private`verbose = TrueQ[OptionValue["Verbose"]]; 
      {FIDev`FIIBP`Private`pd, FIDev`FIIBP`Private`lm, 
        FIDev`FIIBP`Private`em, FIDev`FIIBP`Private`mc, 
        FIDev`FIIBP`Private`sp, FIDev`FIIBP`Private`tp} = 
       FIDev`FIIBP`Private`ExtractBladeFields[FIDev`FIIBP`Private`top]; 
      FIDev`FIIBP`Private`famName = If[ListQ[FIDev`FIIBP`Private`targets] && 
         Length[FIDev`FIIBP`Private`targets] > 0, 
        FIDev`FIIBP`Private`targets[[1,1]], 
        If[Head[FIDev`FIIBP`Private`targets] === j, 
         FIDev`FIIBP`Private`targets[[1]], "Fam"]]; FIDev`FIIBP`Private`fam = 
       If[StringQ[FIDev`FIIBP`Private`famName], FIDev`FIIBP`Private`famName, 
        ToString[FIDev`FIIBP`Private`famName]]; 
      FIDev`FIIBP`Private`epsBlade = Unique["eps"]; 
      FIDev`FIIBP`Private`famSym = Symbol[StringJoin["FIIBP", 
         FIDev`FIIBP`Private`fam, "B", IntegerString[
          Hash[{FIDev`FIIBP`Private`pd, FIDev`FIIBP`Private`lm, 
            FIDev`FIIBP`Private`em, FIDev`FIIBP`Private`mc, 
            FIDev`FIIBP`Private`sp, FIDev`FIIBP`Private`tp, 
            FIDev`FIIBP`Private`numeric, FIDev`FIIBP`Private`epsBlade}, 
           "MD5"], 36]]]; If[FIDev`FIIBP`Private`verbose, 
       Print["    [BladeReduce] defining family ", 
        FIDev`FIIBP`Private`famSym]]; Quiet[Blade`BLFamilyDefine[
        FIDev`FIIBP`Private`famSym, 4 - 2*FIDev`FIIBP`Private`epsBlade, 
        FIDev`FIIBP`Private`pd, FIDev`FIIBP`Private`lm, 
        FIDev`FIIBP`Private`em, FIDev`FIIBP`Private`mc, 
        FIDev`FIIBP`Private`sp, FIDev`FIIBP`Private`tp, 
        FIDev`FIIBP`Private`numeric]]; 
      If[ !KeyExistsQ[Blade`BLFamilyInf, FIDev`FIIBP`Private`famSym], 
       Print["    [BladeReduce] BLFamilyDefine failed for ", 
         FIDev`FIIBP`Private`famSym]; Return[$Failed]]; 
      FIDev`FIIBP`Private`blTargets = If[ListQ[FIDev`FIIBP`Private`targets], 
        (Blade`BL[FIDev`FIIBP`Private`famSym, Rest[List @@ #1]] & ) /@ 
         FIDev`FIIBP`Private`targets, {Blade`BL[FIDev`FIIBP`Private`famSym, 
          Rest[List @@ FIDev`FIIBP`Private`targets]]}]; 
      FIDev`FIIBP`Private`blMasters = (Blade`BL[FIDev`FIIBP`Private`famSym, 
          Rest[List @@ #1]] & ) /@ FIDev`FIIBP`Private`masters; 
      FIDev`FIIBP`Private`blKey = StringJoin["fii", IntegerString[
         Hash[{FIDev`FIIBP`Private`blTargets, FIDev`FIIBP`Private`blMasters, 
           FIDev`FIIBP`Private`prefMI}, "MD5"], 36]]; 
      If[FIDev`FIIBP`Private`verbose, Print["    [BladeReduce] BLReduce: ", 
        Length[FIDev`FIIBP`Private`blTargets], " targets, ", 
        Length[FIDev`FIIBP`Private`blMasters], " preferred masters"]]; 
      FIDev`FIIBP`Private`blRes = CheckAbort[
        Check[Quiet[Blade`BLReduce[FIDev`FIIBP`Private`blTargets, 
           FIDev`FIIBP`Private`blMasters, FIDev`FIIBP`Private`blKey, 
           "PreferredMI" -> FIDev`FIIBP`Private`prefMI, "ReadCacheQ" -> 
            False]], $Failed], $Failed]; 
      If[FIDev`FIIBP`Private`blRes === $Failed || 
         !ListQ[FIDev`FIIBP`Private`blRes] || 
        Length[FIDev`FIIBP`Private`blRes] != 
         Length[FIDev`FIIBP`Private`blTargets], 
       If[FIDev`FIIBP`Private`verbose, Print["    [BladeReduce] preferred \
path failed \[LongDash] falling back to maximal-cut masters"]]; 
        FIDev`FIIBP`Private`blRes = CheckAbort[
          Check[Quiet[Blade`BLReduce[FIDev`FIIBP`Private`blTargets, {}, 
             StringJoin[FIDev`FIIBP`Private`blKey, "_mc"], "ReadCacheQ" -> 
              False]], $Failed], $Failed]; 
        If[FIDev`FIIBP`Private`blRes === $Failed || 
           !ListQ[FIDev`FIIBP`Private`blRes] || 
          Length[FIDev`FIIBP`Private`blRes] != 
           Length[FIDev`FIIBP`Private`blTargets], 
         Print["    [BladeReduce] BLReduce FAILED."]; Return[$Failed]]; 
        FIDev`FIIBP`Private`effMasters = 
         FIDev`FIIBP`Private`bladeExtractMasters[FIDev`FIIBP`Private`blRes, 
          {}], FIDev`FIIBP`Private`effMasters = 
        FIDev`FIIBP`Private`bladeExtractMasters[FIDev`FIIBP`Private`blRes, 
         FIDev`FIIBP`Private`masters]]; FIDev`FIIBP`Private`conv = 
       {Blade`BLInternalEX[FIDev`FIIBP`Private`i_Integer] :> 
         If[FIDev`FIIBP`Private`i <= Length[FIDev`FIIBP`Private`effMasters], 
          FIDev`FIIBP`Private`effMasters[[FIDev`FIIBP`Private`i]], 0], 
        (FIDev`FIIBP`Private`h_)[FIDev`FIIBP`Private`fm_, 
           FIDev`FIIBP`Private`inds_List] /; FIDev`FIIBP`Private`blHeadQ[
           FIDev`FIIBP`Private`h] :> j[If[StringQ[FIDev`FIIBP`Private`fm], 
           FIDev`FIIBP`Private`fm, ToString[FIDev`FIIBP`Private`fm]], 
          Sequence @@ FIDev`FIIBP`Private`inds]}; FIDev`FIIBP`Private`rules = 
       Table[FIDev`FIIBP`Private`targets[[FIDev`FIIBP`Private`i]] -> 
         Together[FIDev`FIIBP`Private`blRes[[FIDev`FIIBP`Private`i]] /. 
            FIDev`FIIBP`Private`conv /. FIDev`FIIBP`Private`epsBlade -> 
            (4 - $d)/2], {FIDev`FIIBP`Private`i, 
         Length[FIDev`FIIBP`Private`targets]}]; 
      Association["Masters" -> FIDev`FIIBP`Private`effMasters, 
       "Rules" -> FIDev`FIIBP`Private`rules, "Method" -> "Blade", 
       "Config" -> Association["Family" -> FIDev`FIIBP`Private`fam, 
         "Numeric" -> FIDev`FIIBP`Private`numeric, "PreferredMI" -> 
          FIDev`FIIBP`Private`prefMI], "Description" -> "FIIBP BladeReduce: \
target integrals reduced to master basis via Blade."]]
 
BladeReduce[FIDev`FIIBP`Private`top_, FIDev`FIIBP`Private`targets_List, 
      FIDev`FIIBP`Private`opts:OptionsPattern[]] /; 
     TopologyObjectQ[FIDev`FIIBP`Private`top] := 
    BladeReduce[FIDev`FIIBP`Private`top, FIDev`FIIBP`Private`targets, {}, 
     FIDev`FIIBP`Private`opts]
 
BladeReduce[FIDev`FIIBP`Private`top_, FIDev`FIIBP`Private`target_j, 
      FIDev`FIIBP`Private`opts:OptionsPattern[]] /; 
     TopologyObjectQ[FIDev`FIIBP`Private`top] := 
    BladeReduce[FIDev`FIIBP`Private`top, {FIDev`FIIBP`Private`target}, {}, 
     FIDev`FIIBP`Private`opts]
 
BladeReduce[FIDev`FIIBP`Private`top_, FIDev`FIIBP`Private`targets__, 
      FIDev`FIIBP`Private`opts:OptionsPattern[]] /; 
     TopologyObjectQ[FIDev`FIIBP`Private`top] := 
    (Message[BladeReduce::badargs]; $Failed)
 
Options[BladeReduce] = {"Numeric" -> {}, "Cut" -> {}, 
     "PreferredMI" -> "None", "Verbose" -> False}
 
BladeReduce /: BladeReduce::badargs = "BladeReduce \:9700\:8981 Topology \
\:5bf9\:8c61\:4e0e\:76ee\:6807\:79ef\:5206\:5217\:8868\:3002"
 
BladeReduce /: BladeReduce::noblade = 
     "Blade \:4e0d\:53ef\:7528 (\:672a\:627e\:5230 Blade.wl)\:3002"
 
BladeReduce /: BladeReduce::usage = "BladeReduce[top, targets] \:6216 \
BladeReduce[top, targets, masters] \:7528 Blade \:5b8c\:6210 IBP \
\:7ea6\:5316, \:8fd4\:56de Association <|\"Masters\", \"Rules\", \
\"Method\"->\"Blade\"|>\:3002\ntargets: j[fam,\[Nu]...] \:6216 {j[...],...}; \
masters: \:9996\:9009\:4e3b\:79ef\:5206\:57fa (\:53ef\:7701\:7565, \:7528 \
Blade \:81ea\:5e26)\:3002\n\:9009\:9879: \"Numeric\"->{m1->1, s->3,...} \
\:8fd0\:52a8\:5b66\:6570\:503c\:89c4\:5219 (\:9ed8\:8ba4 {}, \
\:5168\:7b26\:53f7), \"Cut\"->{}, \
\"PreferredMI\"->\"None\"\:3002\n\:7ea6\:5316\:89c4\:5219\:4e3a $d \
\:4e0e\:8fd0\:52a8\:5b66\:7b26\:53f7\:7684\:6709\:7406\:51fd\:6570\:3002"
 
j /: j::usage = "j[family, n1, n2, ...] \:662f IBP \
\:5173\:7cfb\:4e2d\:7684\:79ef\:5206\:65cf\:5934\:ff0c\:7528\:4e8e\:8868\
\:793a j[\:65cf\:540d, \:6307\:68071, \:6307\:68072, ...]\:3002"
 
TopologyObjectQ[Topology[_Association]] := True
 
TopologyObjectQ[Family[_Association]] := True
 
TopologyObjectQ[_] := False
 
TopologyObjectQ /: TopologyObjectQ::usage = "TopologyObjectQ[expr] \
\:8fd4\:56de True\:ff0c\:82e5 expr \:662f Topology \:6216 Family \
\:5bf9\:8c61\:3002"
 
Topology[FIDev`FIFam`Private`name_String] := 
    Module[{FIDev`FIFam`Private`data}, FIDev`FIFam`Private`data = 
       Lookup[FIDev`FIFam`Private`$topologyDatabase, 
        FIDev`FIFam`Private`name, None]; If[FIDev`FIFam`Private`data === 
        None, FIDev`FIFam`Private`data = 
         Lookup[FIDev`FIFam`Private`$FamilyDatabase, 
          FIDev`FIFam`Private`name, None]; If[FIDev`FIFam`Private`data === 
          None, Message[Topology::notfound, FIDev`FIFam`Private`name]; 
          Return[$Failed], Family[FIDev`FIFam`Private`data]], 
       Topology[FIDev`FIFam`Private`data]]]
 
Topology[FIDev`FIFam`Private`name_String, FIDev`FIFam`Private`rules_List] := 
    ApplyRules[Topology[FIDev`FIFam`Private`name], FIDev`FIFam`Private`rules]
 
Topology /: Topology::notfound = 
     "\:62d3\:6251 `1` \
\:672a\:5728\:6570\:636e\:5e93\:4e2d\:627e\:5230\:3002"
 
Topology /: Topology::usage = "Topology[name] \
\:8fd4\:56de\:9884\:5b9a\:4e49\:7684\:62d3\:6251\:5bf9\:8c61\:3002\nTopology[\
name, rules] \
\:5e94\:7528\:89c4\:5219\:540e\:8fd4\:56de\:65b0\:62d3\:6251\:3002"
 
FIDev`FIFam`Private`$topologyDatabase = 
    <|"TAD" -> <|"Label" -> "1L0P", "Loop" -> {l}, "Leg" -> {}, 
       "Propagators" -> {l^2 - m1}, "MomCons" -> {}, "Replacements" -> {}, 
       "Top" -> {1}|>, "BUB" -> <|"Label" -> "1L2P", "Loop" -> {l}, 
       "Leg" -> {p1}, "Propagators" -> {l^2 - m1, -m2 + (l + p1)^2}, 
       "MomCons" -> {p2 -> -p1}, "Replacements" -> {p1^2 -> s}, 
       "Top" -> {1, 1}|>, "TRI" -> <|"Label" -> "1L3P", "Loop" -> {l}, 
       "Leg" -> {p1, p2}, "Propagators" -> {l^2 - m1, -m2 + (l + p1)^2, 
         -m3 + (l + p1 + p2)^2}, "MomCons" -> {p3 -> -p1 - p2}, 
       "Replacements" -> {p1^2 -> M1, p2^2 -> M2, 
         p1*p2 -> (-M1 - M2 + M3)/2}, "Top" -> {1, 1, 1}|>, 
     "BOX" -> <|"Label" -> "1L4P", "Loop" -> {l}, "Leg" -> {p1, p2, p3}, 
       "Propagators" -> {l^2 - m1, -m2 + (l + p1)^2, -m3 + (l + p1 + p2)^2, 
         -m4 + (l + p1 + p2 + p3)^2}, "MomCons" -> {p4 -> -p1 - p2 - p3}, 
       "Replacements" -> {p1^2 -> M1, p2^2 -> M2, p3^2 -> M3, 
         p1*p2 -> (-M1 - M2 + s)/2, p2*p3 -> (-M2 - M3 + t)/2, 
         p1*p3 -> (M2 + M4 - s - t)/2}, "Top" -> {1, 1, 1, 1}|>, 
     "VC111" -> <|"Label" -> "2L0P", "Loop" -> {l1, l2}, "Leg" -> {}, 
       "Propagators" -> {l1^2 - m1, l2^2 - m2, (l1 + l2)^2 - m3}, 
       "MomCons" -> {}, "Replacements" -> {}, "Top" -> {1, 1, 1}|>, 
     "SR212" -> <|"Label" -> "2L2P", "Loop" -> {l1, l2}, "Leg" -> {p1}, 
       "Propagators" -> {l1^2 - m1, -m2 + (l1 + p1)^2, l2^2 - m3, 
         -m4 + (l2 + p1)^2, -m5 + (l1 + l2 + p1)^2}, 
       "MomCons" -> {p2 -> -p1}, "Replacements" -> {p1^2 -> s}, 
       "Top" -> {1, 1, 1, 1, 1}|>, "bub0" -> <|"Label" -> "1L2P", 
       "Loop" -> {l}, "Leg" -> {p1}, "Propagators" -> {l^2, (l + p1)^2}, 
       "MomCons" -> {p2 -> -p1}, "Replacements" -> {p1^2 -> s}, 
       "Top" -> {1, 1}|>, "bub1" -> <|"Label" -> "1L2P", "Loop" -> {l}, 
       "Leg" -> {p1}, "Propagators" -> {l^2 - m, (l + p1)^2}, 
       "MomCons" -> {p2 -> -p1}, "Replacements" -> {p1^2 -> s}, 
       "Top" -> {1, 1}|>, "bubEqual" -> <|"Label" -> "1L2P", "Loop" -> {l}, 
       "Leg" -> {p1}, "Propagators" -> {l^2 - m1, -m1 + (l + p1)^2}, 
       "MomCons" -> {p2 -> -p1}, "Replacements" -> {p1^2 -> s}, 
       "Top" -> {1, 1}|>, "tri0" -> <|"Label" -> "1L3P", "Loop" -> {l}, 
       "Leg" -> {p1, p2}, "Propagators" -> {l^2, (l + p1)^2, 
         (l + p1 + p2)^2}, "MomCons" -> {p3 -> -p1 - p2}, 
       "Replacements" -> {p1^2 -> M1, p2^2 -> M2, 
         p1*p2 -> (-M1 - M2 + M3)/2}, "Top" -> {1, 1, 1}|>, 
     "triEqual" -> <|"Label" -> "1L3P", "Loop" -> {l}, "Leg" -> {p1, p2}, 
       "Propagators" -> {l^2 - m1, -m1 + (l + p1)^2, -m1 + (l + p1 + p2)^2}, 
       "MomCons" -> {p3 -> -p1 - p2}, "Replacements" -> 
        {p1^2 -> M1, p2^2 -> M2, p1*p2 -> (-M1 - M2 + M3)/2}, 
       "Top" -> {1, 1, 1}|>|>
 
FIDev`FIFam`Private`$FamilyDatabase = 
    <|"bub00" -> <|"Label" -> "1L2P", "Description" -> 
        "1-loop bubble, msq=0", "Loop" -> {k1}, "Leg" -> {p1}, 
       "Propagators" -> {k1^2, (k1 - p1)^2}, "MomCons" -> {}, 
       "Replacements" -> {p1^2 -> s}, "Top" -> {1, 1}, 
       "Numeric" -> {s -> 3, msq -> 0, "d" -> 1/3}, "Modulus" -> 179424673|>, 
     "bub10" -> <|"Label" -> "1L2P", "Description" -> "1-loop bubble, msq=1", 
       "Loop" -> {k1}, "Leg" -> {p1}, "Propagators" -> 
        {k1^2 - msq, (k1 - p1)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> s}, "Top" -> {1, 1}, "Numeric" -> {s -> 3, msq -> 1, 
         "d" -> 1/3}, "Modulus" -> 179424673|>, 
     "bub11" -> <|"Label" -> "1L2P", "Description" -> 
        "1-loop bubble, both-massive, msq=1", "Loop" -> {k1}, "Leg" -> {p1}, 
       "Propagators" -> {k1^2 - msq, -msq + (k1 - p1)^2}, "MomCons" -> {}, 
       "Replacements" -> {p1^2 -> s}, "Top" -> {1, 1}, 
       "Numeric" -> {s -> 3, msq -> 1, "d" -> 1/3}, "Modulus" -> 179424673|>, 
     "Tri" -> <|"Label" -> "1L3P", "Description" -> 
        "1-loop triangle, 3 props, s1=3,s2=8,s3=0", "Loop" -> {k1}, 
       "Leg" -> {p1, p2}, "Propagators" -> {k1^2 - msq, -msq + (k1 - p1)^2, 
         -msq + (k1 + p2)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> s1, p2^2 -> s2, (p1 + p2)^2 -> s3, 
         p1*p2 -> (-s1 - s2 + s3)/2}, "Top" -> {1, 1, 1}, 
       "Numeric" -> {s1 -> 3, s2 -> 8, s3 -> 0, msq -> 0, "d" -> 1/3}, 
       "Modulus" -> 179424673|>, "Box" -> <|"Label" -> "1L4P", 
       "Description" -> "1-loop box, 4 props, s=3,t=2,u=-5", "Loop" -> {k1}, 
       "Leg" -> {p1, p2, p3}, "Propagators" -> {k1^2 - msq, 
         -msq + (k1 - p1)^2, -msq + (k1 - p1 - p2)^2, 
         -msq + (k1 - p1 - p2 - p3)^2}, "MomCons" -> {}, 
       "Replacements" -> {p1^2 -> s, p2^2 -> t, p3^2 -> u, (p1 + p2)^2 -> 0, 
         (p2 + p3)^2 -> 0, (p1 + p2 + p3)^2 -> s + t + u, 
         p1*p2 -> (-s - t)/2, p2*p3 -> (-t - u)/2, 
         p1*p3 -> (-s + 2*t - u)/2}, "Top" -> {1, 1, 1, 1}, 
       "Numeric" -> {s -> 3, t -> 2, msq -> 0, "d" -> 1/3, u -> -5}, 
       "Modulus" -> 179424673|>, "SR212" -> <|"Label" -> "2L2P", 
       "Description" -> "Sunrise 2L1P, massless, s=1", "Loop" -> {l1, l2}, 
       "Leg" -> {p}, "Propagators" -> {l1^2, (l1 + p)^2, l2^2, (l2 + p)^2, 
         (l1 + l2 + p)^2}, "MomCons" -> {}, "Replacements" -> {p^2 -> s}, 
       "Top" -> {1, 1, 1, 1, 1}, "Numeric" -> {s -> 1, "d" -> 1/13}, 
       "Modulus" -> 179424673|>, "SR212-3m" -> <|"Label" -> "2L2P", 
       "Description" -> "Sunrise 2L2P, 3-massive (props 1,3,5), s=3/2", 
       "Loop" -> {l1, l2}, "Leg" -> {p}, "Propagators" -> 
        {l1^2 - msq, (l1 + p)^2, l2^2 - msq, (l2 + p)^2, 
         -msq + (l1 + l2 + p)^2}, "MomCons" -> {}, "Replacements" -> 
        {p^2 -> s}, "Top" -> {1, 0, 1, 0, 1}, "Numeric" -> 
        {s -> 3/2, msq -> 1, "d" -> 1/7}, "Modulus" -> 179424673|>, 
     "SR212-5m" -> <|"Label" -> "2L2P", "Description" -> 
        "Sunrise 2L2P, all-massive, s=0", "Loop" -> {l1, l2}, "Leg" -> {p}, 
       "Propagators" -> {l1^2 - msq, -msq + (l1 + p)^2, l2^2 - msq, 
         -msq + (l2 + p)^2, -msq + (l1 + l2 + p)^2}, "MomCons" -> {}, 
       "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1}, 
       "Numeric" -> {s -> 0, msq -> 1, "d" -> 1/13}, 
       "Modulus" -> 179424673|>, "NP222" -> <|"Label" -> "2L3P", 
       "Description" -> "Non-Planar 2L3P, s=1,s2=0,m=0", "Loop" -> {l1, l2}, 
       "Leg" -> {p1, p2}, "Propagators" -> {-msq + (l2 + p1)^2, 
         (l1 - l2 - p1 - p2)^2, l2^2 - msq, -msq + (l1 - p2)^2, (l1 - l2)^2, 
         l1^2 - msq, (l1 + p1)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> 0, p2^2 -> s2, p1*p2 -> (s - s2)/2}, 
       "Top" -> {1, 1, 1, 1, 1, 1, 1}, "Numeric" -> {s -> 1, s2 -> 0, 
         msq -> 0, "d" -> 1/13}, "Modulus" -> 179424673|>, 
     "TB123" -> <|"Label" -> "2L3P", "Description" -> 
        "Tri-Box 2L3P, massless, s=3,s1=2,s2=4", "Loop" -> {l1, l2}, 
       "Leg" -> {p1, p2}, "Propagators" -> {l1^2, (l1 - p1)^2, 
         (l1 - p1 - p2)^2, (l2 + p1 + p2)^2, l2^2, (l1 + l2)^2, (l2 + p1)^2}, 
       "MomCons" -> {}, "Replacements" -> {p1^2 -> s1, p2^2 -> s2, 
         p1*p2 -> (s - s1 - s2)/2}, "Top" -> {1, 1, 1, 1, 1, 1, 0}, 
       "Numeric" -> {s -> 3, s1 -> 2, s2 -> 4, msq -> 0, "d" -> 1/13}, 
       "Modulus" -> 179424673|>, "TB123m" -> <|"Label" -> "2L3P", 
       "Description" -> "Tri-Box 2L3P, massive, s=3,s1=2,s2=5,m=1", 
       "Loop" -> {l1, l2}, "Leg" -> {p1, p2}, "Propagators" -> 
        {l1^2 - msq, -msq + (l1 - p1)^2, -msq + (l1 - p1 - p2)^2, 
         -msq + (l2 + p1 + p2)^2, l2^2 - msq, (l1 + l2)^2 - msq, 
         (l2 + p1)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> s1, p2^2 -> s2, p1*p2 -> (s - s1 - s2)/2}, 
       "Top" -> {1, 1, 1, 1, 1, 1, 0}, "Numeric" -> {s -> 3, s1 -> 2, 
         s2 -> 5, msq -> 1, "d" -> 1/13}, "Modulus" -> 179424673|>, 
     "DB313" -> <|"Label" -> "2L4P", "Description" -> 
        "Double Box 2L4P, s=2,t=3", "Loop" -> {l1, l2}, 
       "Leg" -> {p1, p2, p4}, "Propagators" -> {l1^2, (l1 + p1)^2, 
         (l1 + p1 + p2)^2, (l2 - p1 - p2)^2, (l2 + p4)^2, l2^2, (l1 + l2)^2, 
         (l2 + p2)^2, (l1 + p4)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> 0, p2^2 -> 0, p4^2 -> 0, p1*p2 -> s/2, p2*p4 -> (-s - t)/2, 
         p1*p4 -> t/2}, "Top" -> {1, 1, 1, 1, 1, 1, 1, 0, 0}, 
       "Numeric" -> {s -> 2, t -> 3, "d" -> 1/3}, "Modulus" -> 179424673|>, 
     "NP322" -> <|"Label" -> "2L4P", "Description" -> 
        "Non-Planar 2L4P, massless, s=1,t=5", "Loop" -> {k1, k2}, 
       "Leg" -> {p1, p2, p4}, "Propagators" -> {-msq + (k2 + p1)^2, 
         (k1 - k2 - p1 - p2)^2, k2^2 - msq, -msq + (k1 - p2)^2, (k1 - k2)^2, 
         k1^2 - msq, (k1 - k2 + p4)^2, (k1 + p1)^2, (k1 + p4)^2}, 
       "MomCons" -> {}, "Replacements" -> {p1^2 -> m1, p2^2 -> m2, p4^2 -> 0, 
         p1*p2 -> (-m1 - m2 + s)/2, p1*p4 -> (-m1 + t)/2, 
         p2*p4 -> (m1 - s - t)/2}, "Top" -> {1, 1, 1, 1, 1, 1, 1, 1, 1}, 
       "Numeric" -> {s -> 1, t -> 5, m1 -> 0, m2 -> 0, msq -> 0, "d" -> 1/7}, 
       "Modulus" -> 179424673|>, "NP322m" -> <|"Label" -> "2L4P", 
       "Description" -> "Non-Planar 2L4P, massive, s=3,t=2,m1=1,m2=4,m=1", 
       "Loop" -> {k1, k2}, "Leg" -> {p1, p2, p4}, "Propagators" -> 
        {-msq + (k2 + p1)^2, (k1 - k2 - p1 - p2)^2, k2^2 - msq, 
         -msq + (k1 - p2)^2, (k1 - k2)^2, k1^2 - msq, (k1 - k2 + p4)^2, 
         (k1 + p1)^2, (k1 + p4)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> m1, p2^2 -> m2, p4^2 -> 0, p1*p2 -> (-m1 - m2 + s)/2, 
         p1*p4 -> (-m1 + t)/2, p2*p4 -> (m1 - s - t)/2}, 
       "Top" -> {1, 1, 1, 1, 1, 1, 1, 1, 1}, "Numeric" -> 
        {s -> 3, t -> 2, m1 -> 1, m2 -> 4, msq -> 1, "d" -> 1/3}, 
       "Modulus" -> 179424673|>, "DP323" -> <|"Label" -> "2L5P", 
       "Description" -> 
        "Double Pentagon 2L5P, s12=4,s13=7,s14=8,s23=1,s24=2,m=3", 
       "Loop" -> {k1, k2}, "Leg" -> {p1, p2, p3, p4}, 
       "Propagators" -> {k1^2 - msq, -msq + (k1 - p1)^2, 
         -msq + (k1 - p1 - p2)^2, k2^2 - msq, -msq + (k2 - p1 - p2 - p3)^2, 
         -msq + (k2 - p1 - p2 - p3 - p4)^2, (k1 - k2)^2 - msq, 
         -msq + (k1 - k2 + p3)^2, (k1 - p1 - p2 - p3 - p4)^2, (k2 - p1)^2, 
         (k2 - p1 - p2)^2}, "MomCons" -> {}, "Replacements" -> 
        {p1^2 -> 0, p2^2 -> 0, p3^2 -> 0, p4^2 -> 0, p1*p2 -> s12/2, 
         p1*p3 -> s13/2, p1*p4 -> s14/2, p2*p3 -> s23/2, p2*p4 -> s24/2, 
         p3*p4 -> (-s12 - s13 - s14 - s23 - s24)/2}, 
       "Top" -> {1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0}, 
       "Numeric" -> {s12 -> 4, s13 -> 7, s14 -> 8, s23 -> 1, s24 -> 2, 
         msq -> 3, "d" -> 1/3}, "Modulus" -> 179424673|>, 
     "BN3L" -> <|"Label" -> "3L0P", "Description" -> 
        "3-Loop Banana, vacuum, msq=1", "Loop" -> {l1, l2, l3}, "Leg" -> {}, 
       "Propagators" -> {l1^2 - msq, l2^2 - msq, l3^2 - msq, 
         (l1 - l2)^2 - msq, (l2 - l3)^2 - msq, (-l1 + l3)^2 - msq}, 
       "MomCons" -> {}, "Replacements" -> {}, "Top" -> {1, 1, 1, 1, 1, 1}, 
       "Numeric" -> {msq -> 1, "d" -> 1/13}, "Modulus" -> 179424673|>, 
     "BN3L1P" -> <|"Label" -> "3L2P", "Description" -> 
        "3-Loop Banana 2-Point, massless, s=1", "Loop" -> {l1, l2, l3}, 
       "Leg" -> {p}, "Propagators" -> {l1^2, (l1 + p)^2, (l2 + p)^2, l2^2, 
         l3^2, (l1 - l2)^2, (l2 - l3)^2, (-l1 + l3)^2, (l3 - p)^2}, 
       "MomCons" -> {}, "Replacements" -> {p^2 -> s}, 
       "Top" -> {1, 1, 1, 1, 1, 1, 1, 1, 0}, "Numeric" -> 
        {s -> 1, "d" -> 1/13}, "Modulus" -> 179424673|>, 
     "BN3L1Pm" -> <|"Label" -> "3L2P", "Description" -> 
        "3-Loop Banana 2-Point, massive, s=1,msq=1", "Loop" -> {l1, l2, l3}, 
       "Leg" -> {p}, "Propagators" -> {l1^2 - msq, -msq + (l1 + p)^2, 
         -msq + (l2 + p)^2, l2^2 - msq, l3^2 - msq, (l1 - l2)^2 - msq, 
         (l2 - l3)^2 - msq, (-l1 + l3)^2 - msq, (l3 - p)^2}, "MomCons" -> {}, 
       "Replacements" -> {p^2 -> s}, "Top" -> {1, 1, 1, 1, 1, 1, 1, 1, 0}, 
       "Numeric" -> {s -> 1, msq -> 1, "d" -> 1/13}, 
       "Modulus" -> 179424673|>|>
 
Family[FIDev`FIFam`Private`name_String] := Module[{FIDev`FIFam`Private`data}, 
     FIDev`FIFam`Private`data = Lookup[FIDev`FIFam`Private`$FamilyDatabase, 
        FIDev`FIFam`Private`name, None]; If[FIDev`FIFam`Private`data === 
        None, Message[Family::notfound, FIDev`FIFam`Private`name]; 
        Return[$Failed], Family[FIDev`FIFam`Private`data]]]
 
Family /: Family::notfound = 
     "\:79ef\:5206\:65cf `1` \:4e0d\:5728\:6570\:636e\:5e93\:4e2d\:3002"
 
Family /: Family::usage = "Family[name] \
\:4ece\:79ef\:5206\:65cf\:6570\:636e\:5e93\:8fd4\:56de Family \
\:5bf9\:8c61\:3002"
 
ApplyRules[(FIDev`FIFam`Private`obj_)?TopologyObjectQ, 
     FIDev`FIFam`Private`rules_List, FIDev`FIFam`Private`fields_:
      {"Propagators", "MomCons", "Replacements"}] := 
    Module[{FIDev`FIFam`Private`newdata = FIDev`FIFam`Private`obj[[1]]}, 
     Scan[If[KeyExistsQ[FIDev`FIFam`Private`newdata, #1], 
         FIDev`FIFam`Private`newdata[#1] = FIDev`FIFam`Private`newdata[#1] /. 
           FIDev`FIFam`Private`rules] & , FIDev`FIFam`Private`fields]; 
      Head[FIDev`FIFam`Private`obj][FIDev`FIFam`Private`newdata]]
 
ApplyRules[FIDev`FIFam`Private`name_String, FIDev`FIFam`Private`rules_List, 
     FIDev`FIFam`Private`opts___] := 
    ApplyRules[Topology[FIDev`FIFam`Private`name], FIDev`FIFam`Private`rules, 
      FIDev`FIFam`Private`opts] /; Topology[FIDev`FIFam`Private`name] =!= 
      $Failed
 
ApplyRules /: ApplyRules::usage = "ApplyRules[top, rules] \
\:5c06\:89c4\:5219\:4f5c\:7528\:4e8e\:62d3\:6251\:7684 \
Propagators\:3001MomCons \:548c Replacements \
\:5b57\:6bb5\:ff0c\:8fd4\:56de\:4e00\:4e2a\:65b0\:7684\:540c\:7c7b\:578b\
\:5bf9\:8c61\:3002"
 
FIDev`FIIBP`Private`loadBlade[] := Module[{FIDev`FIIBP`Private`cands, 
      FIDev`FIIBP`Private`c, FIDev`FIIBP`Private`ok = False}, 
     If[Length[DownValues[Blade`BLReduce]] > 0, FIDev`FIIBP`Private`ok = 
        True]; FIDev`FIIBP`Private`cands = 
       {FileNameJoin[{FIDev`FIIBP`Private`$FIDevRoot, "..", "blade", 
          "Blade.wl"}], "/home/ykm/work-knowledge/Projects/blade/Blade.wl", 
        "/tmp/blade/Blade.wl", FileNameJoin[{$HomeDirectory, "blade", 
          "Blade.wl"}]}; FIDev`FIIBP`Private`cands = 
       DeleteDuplicates[FIDev`FIIBP`Private`cands]; 
      Do[If[FIDev`FIIBP`Private`ok, Break[]]; 
        If[FileExistsQ[FIDev`FIIBP`Private`c], 
         Quiet[Check[Get[FIDev`FIIBP`Private`c], Null]]; 
          If[Length[DownValues[Blade`BLReduce]] > 0, FIDev`FIIBP`Private`ok = 
            True]], {FIDev`FIIBP`Private`c, FIDev`FIIBP`Private`cands}]; 
      FIDev`FIIBP`Private`ok]
 
FIDev`FIIBP`Private`ExtractBladeFields[FIDev`FIIBP`Private`top_] := 
    Module[{FIDev`FIIBP`Private`pd, FIDev`FIIBP`Private`lm, 
      FIDev`FIIBP`Private`em, FIDev`FIIBP`Private`mc, FIDev`FIIBP`Private`sp, 
      FIDev`FIIBP`Private`tp}, FIDev`FIIBP`Private`pd = 
       PDList[FIDev`FIIBP`Private`top]; FIDev`FIIBP`Private`lm = 
       LoopMom[FIDev`FIIBP`Private`top]; FIDev`FIIBP`Private`em = 
       ExtMom[FIDev`FIIBP`Private`top]; FIDev`FIIBP`Private`mc = 
       If[AssociationQ[FIDev`FIIBP`Private`top] && KeyExistsQ[
          FIDev`FIIBP`Private`top, "MomCons"], FIDev`FIIBP`Private`top[
         "MomCons"], {}]; FIDev`FIIBP`Private`sp = 
       SPRule[FIDev`FIIBP`Private`top]; FIDev`FIIBP`Private`tp = 
       If[AssociationQ[FIDev`FIIBP`Private`top] && KeyExistsQ[
          FIDev`FIIBP`Private`top, "Top"], FIDev`FIIBP`Private`top["Top"], 
        Table[1, Length[FIDev`FIIBP`Private`pd]]]; {FIDev`FIIBP`Private`pd, 
       FIDev`FIIBP`Private`lm, FIDev`FIIBP`Private`em, 
       FIDev`FIIBP`Private`mc, FIDev`FIIBP`Private`sp, 
       FIDev`FIIBP`Private`tp}]
 
PDList[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    Propagators[FIDev`FIFam`Private`obj]
 
PDList /: PDList::usage = "PDList[top] \:662f Propagators[top] \
\:7684\:522b\:540d\:ff0c\:8fd4\:56de\:4f20\:64ad\:5b50\:5217\:8868\:3002"
 
Propagators[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    FIDev`FIFam`Private`obj[[1]]["Propagators"]
 
Propagators /: Propagators::usage = "Propagators[top] \
\:8fd4\:56de\:62d3\:6251\:7684\:4f20\:64ad\:5b50\:5217\:8868\:3002"
 
LoopMom[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    Loop[FIDev`FIFam`Private`obj]
 
LoopMom /: LoopMom::usage = "LoopMom[top] \:662f Loop[top] \
\:7684\:522b\:540d\:ff0c\:8fd4\:56de\:5708\:52a8\:91cf\:5217\:8868\:3002"
 
Loop[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    FIDev`FIFam`Private`obj[[1]]["Loop"]
 
Loop /: Loop::usage = "Loop[top] \
\:8fd4\:56de\:62d3\:6251\:7684\:5708\:52a8\:91cf\:5217\:8868\:3002"
 
ExtMom[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    Leg[FIDev`FIFam`Private`obj]
 
ExtMom /: ExtMom::usage = "ExtMom[top] \:662f Leg[top] \
\:7684\:522b\:540d\:ff0c\:8fd4\:56de\:5916\:817f\:52a8\:91cf\:5217\:8868\
\:3002"
 
Leg[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    FIDev`FIFam`Private`obj[[1]]["Leg"]
 
Leg /: Leg::usage = "Leg[top] \
\:8fd4\:56de\:62d3\:6251\:7684\:5916\:817f\:52a8\:91cf\:5217\:8868\:3002"
 
SPRule[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    Replacements[FIDev`FIFam`Private`obj]
 
SPRule /: SPRule::usage = "SPRule[top] \:662f Replacements[top] \
\:7684\:522b\:540d\:ff0c\:8fd4\:56de\:6807\:91cf\:79ef\:66ff\:6362\:89c4\
\:5219\:3002"
 
Replacements[(FIDev`FIFam`Private`obj_)?TopologyObjectQ] := 
    Lookup[FIDev`FIFam`Private`obj[[1]], "Replacements", {}]
 
Replacements /: Replacements::usage = "Replacements[top] \
\:8fd4\:56de\:62d3\:6251\:7684\:6807\:91cf\:79ef/Mandelstam \
\:66ff\:4ee3\:89c4\:5219\:3002"
 
FIDev`FIIBP`Private`bladeExtractMasters[FIDev`FIIBP`Private`reduced_List, 
     FIDev`FIIBP`Private`userMasters_List] := 
    Module[{FIDev`FIIBP`Private`extraBL, FIDev`FIIBP`Private`jexprs}, 
     FIDev`FIIBP`Private`extraBL = DeleteDuplicates[
        Cases[FIDev`FIIBP`Private`reduced, Blade`BL[FIDev`FIIBP`Private`fam_, 
           FIDev`FIIBP`Private`inds_List] :> 
          j[If[StringQ[FIDev`FIIBP`Private`fam], FIDev`FIIBP`Private`fam, 
            If[Head[FIDev`FIIBP`Private`fam] === Symbol, SymbolName[
              FIDev`FIIBP`Private`fam], ToString[FIDev`FIIBP`Private`fam]]], 
           Sequence @@ FIDev`FIIBP`Private`inds], Infinity]]; 
      DeleteDuplicates[Join[FIDev`FIIBP`Private`userMasters, 
        FIDev`FIIBP`Private`extraBL]]]
 
FIDev`FIIBP`Private`blHeadQ[FIDev`FIIBP`Private`h_] := 
    Head[FIDev`FIIBP`Private`h] === Symbol && 
     SymbolName[FIDev`FIIBP`Private`h] === "BL"
 
$d /: $d::usage = "$d \
\:662f\:65f6\:7a7a\:7ef4\:5ea6\:7b26\:53f7\:ff0c\:7528\:4e8e IBP \
\:751f\:6210\:4e2d\:7684\:7ef4\:5ea6\:53c2\:6570\:3002"
 
mast = BladeReduce[$Failed, {j["SR212m3", 1, -1, 1, 0, 1], 
       j["SR212m3", 1, 0, 1, -1, 1], j["SR212m3", 1, -1, 1, -1, 1], 
       j["SR212m3", 1, -2, 1, 0, 1], j["SR212m3", 1, 0, 1, -2, 1], 
       j["SR212m3", 2, -1, 1, 0, 1], j["SR212m3", 2, 0, 1, -1, 1], 
       j["SR212m3", 1, -1, 2, 0, 1], j["SR212m3", 1, 0, 2, -1, 1], 
       j["SR212m3", 1, -1, 1, 0, 2], j["SR212m3", 1, 0, 1, -1, 2], 
       j["SR212m3", 2, -1, 1, -1, 1], j["SR212m3", 2, -2, 1, 0, 1], 
       j["SR212m3", 1, -1, 2, -1, 1], j["SR212m3", 1, -2, 2, 0, 1]}][
     "Masters"]
 
targets = {j["SR212m3", 1, -1, 1, 0, 1], j["SR212m3", 1, 0, 1, -1, 1], 
     j["SR212m3", 1, -1, 1, -1, 1], j["SR212m3", 1, -2, 1, 0, 1], 
     j["SR212m3", 1, 0, 1, -2, 1], j["SR212m3", 2, -1, 1, 0, 1], 
     j["SR212m3", 2, 0, 1, -1, 1], j["SR212m3", 1, -1, 2, 0, 1], 
     j["SR212m3", 1, 0, 2, -1, 1], j["SR212m3", 1, -1, 1, 0, 2], 
     j["SR212m3", 1, 0, 1, -1, 2], j["SR212m3", 2, -1, 1, -1, 1], 
     j["SR212m3", 2, -2, 1, 0, 1], j["SR212m3", 1, -1, 2, -1, 1], 
     j["SR212m3", 1, -2, 2, 0, 1]}
 
numericRules = {msq -> 1, s -> 3/2}
rulesA = <|j["SR212m3", 1, -1, 1, 0, 1] -> 
      (2*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        3*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/2, 
     j["SR212m3", 1, 0, 1, -1, 1] -> 
      (2*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        3*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/2, 
     j["SR212m3", 1, -1, 1, -1, 1] -> 
      j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1], 
     j["SR212m3", 1, -2, 1, 0, 1] -> 
      (-8*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        46*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        27*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/4, 
     j["SR212m3", 1, 0, 1, -2, 1] -> 
      (-8*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        46*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        27*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/4, 
     j["SR212m3", 2, -1, 1, 0, 1] -> 
      (112*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] - 
        84*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] - 
        476*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        336*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        454*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] + 
        225*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/
       60, j["SR212m3", 2, 0, 1, -1, 1] -> 
      (-64*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        48*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        242*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        177*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        178*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] - 
        90*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/30, 
     j["SR212m3", 1, -1, 2, 0, 1] -> 
      (-64*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        48*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        242*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        177*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        178*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] - 
        90*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/30, 
     j["SR212m3", 1, 0, 2, -1, 1] -> 
      (112*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] - 
        84*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] - 
        476*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        336*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        454*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] + 
        225*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/
       60, j["SR212m3", 1, -1, 1, 0, 2] -> 
      (-64*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        48*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        242*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        177*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        178*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] - 
        90*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/30, 
     j["SR212m3", 1, 0, 1, -1, 2] -> 
      (-64*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        48*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        242*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        177*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        178*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] - 
        90*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/30, 
     j["SR212m3", 2, -1, 1, -1, 1] -> 
      (-32*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        24*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        46*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        21*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        16*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/60, 
     j["SR212m3", 2, -2, 1, 0, 1] -> 
      (1136*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] - 
        852*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] - 
        4708*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        3408*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        3842*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] + 
        2025*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/
       120, j["SR212m3", 1, -1, 2, -1, 1] -> 
      (-32*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        24*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        46*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        21*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        16*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/60, 
     j["SR212m3", 1, -2, 2, 0, 1] -> 
      (-512*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        384*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1] + 
        1966*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] - 
        1401*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0] + 
        1694*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1] - 
        810*$d*j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1])/
       60|>
 
j /: j::usage = "j[family, n1, n2, ...] \:662f IBP \
\:5173\:7cfb\:4e2d\:7684\:79ef\:5206\:65cf\:5934\:ff0c\:7528\:4e8e\:8868\
\:793a j[\:65cf\:540d, \:6307\:68071, \:6307\:68072, ...]\:3002"
 
$d /: $d::usage = "$d \
\:662f\:65f6\:7a7a\:7ef4\:5ea6\:7b26\:53f7\:ff0c\:7528\:4e8e IBP \
\:751f\:6210\:4e2d\:7684\:7ef4\:5ea6\:53c2\:6570\:3002"
 
mast = {j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 0], 
     j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, 0, 1, 0, 1], 
     j["FIIBPSR212m3Bd5xafz08573hy56p82xsjzyjv", 1, -1, 1, -1, 1]}
 
targets = {j["SR212m3", 1, -1, 1, 0, 1], j["SR212m3", 1, 0, 1, -1, 1], 
     j["SR212m3", 1, -1, 1, -1, 1], j["SR212m3", 1, -2, 1, 0, 1], 
     j["SR212m3", 1, 0, 1, -2, 1], j["SR212m3", 2, -1, 1, 0, 1], 
     j["SR212m3", 2, 0, 1, -1, 1], j["SR212m3", 1, -1, 2, 0, 1], 
     j["SR212m3", 1, 0, 2, -1, 1], j["SR212m3", 1, -1, 1, 0, 2], 
     j["SR212m3", 1, 0, 1, -1, 2], j["SR212m3", 2, -1, 1, -1, 1], 
     j["SR212m3", 2, -2, 1, 0, 1], j["SR212m3", 1, -1, 2, -1, 1], 
     j["SR212m3", 1, -2, 2, 0, 1]}
 
numericRules = {msq -> 1, s -> 3/2}
rulesA = Association[res["Rules"]]
 
res = $Failed
 
mast = $Failed["Masters"]
 
targets = {j["SR212-3m", 1, -1, 1, 0, 1], j["SR212-3m", 1, 0, 1, -1, 1], 
     j["SR212-3m", 1, -1, 1, -1, 1], j["SR212-3m", 1, -2, 1, 0, 1], 
     j["SR212-3m", 1, 0, 1, -2, 1], j["SR212-3m", 2, -1, 1, 0, 1], 
     j["SR212-3m", 2, 0, 1, -1, 1], j["SR212-3m", 1, -1, 2, 0, 1], 
     j["SR212-3m", 1, 0, 2, -1, 1], j["SR212-3m", 1, -1, 1, 0, 2], 
     j["SR212-3m", 1, 0, 1, -1, 2], j["SR212-3m", 2, -1, 1, -1, 1], 
     j["SR212-3m", 2, -2, 1, 0, 1], j["SR212-3m", 1, -1, 2, -1, 1], 
     j["SR212-3m", 1, -2, 2, 0, 1]}
 
j /: j::usage = "j[family, n1, n2, ...] \:662f IBP \
\:5173\:7cfb\:4e2d\:7684\:79ef\:5206\:65cf\:5934\:ff0c\:7528\:4e8e\:8868\
\:793a j[\:65cf\:540d, \:6307\:68071, \:6307\:68072, ...]\:3002"
 
numericRules = {msq -> 1, s -> 3/2}
