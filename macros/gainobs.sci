function []=gainobs(pole,ue)
//[]=gainobs(pole,[ue])
// computes the gain matrix l for the observer of
// the competition model
// such that the poles of f -l*h are given by
// the column vector pole
//!
// Copyright Inria, Enpc
if nargin==1 then ue=1;end
[f,g,h]=lincomp(ue);
l=ppol(f',h',pole);
l=l';
resume(f=f,g=g,h=h,l=l);
endfunction
