if LoadPackage("primgrp")<>true then Error("PrimGrp unavailable"); fi;
SetPrintFormattingStatus("*stdout*",false);
for n in [2..108] do
 for j in [1..NrPrimitiveGroups(n)] do
   G:=PrimitiveGroup(n,j);
   Print(n," ",j," ",List(GeneratorsOfGroup(G),g->List([1..n],i->i^g)),"\n");
 od;
od;
QUIT;
