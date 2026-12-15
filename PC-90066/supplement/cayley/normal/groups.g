if LoadPackage("smallgrp")<>true then Error("SmallGrp unavailable"); fi;
SetPrintFormattingStatus("*stdout*",false);
for n in [2..108] do
 for j in [1..NumberSmallGroups(n)] do
  G:=SmallGroup(n,j);
  if not IsAbelian(G) then
   L:=AsSSortedList(G);
   T:=MultiplicationTable(L);
   Print(n," ",j," ",Concatenation(T),"\n");
  fi;
 od;
od;
QUIT;
