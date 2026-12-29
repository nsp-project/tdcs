function []=exemple()
// an example of gain computation with Riccati equations
// followed by a simulation.
//!
// Copyright Inria, Enpc
systems();
ue=1;
xe=equilcom(ue);
[f,g,h,vv]=lincomp(ue);
obsric(3,1,1);
comric(3,1,1);
boucle('bcomp',0.1,[0,150,50,210],[100,10]);
endfunction
