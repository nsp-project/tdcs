function []=gaincom(pole,ue)
//[]=gaincom(pole,[ue])
// computes the gain matrix k for the control of
// the competition model
// such that the poles of f -g*k are given by
// the column vector pole
//!
// Copyright Inria, Enpc
if nargin==1 then ue=1;end
[f,g,h]=lincomp(ue);
k=ppol(f,g,pole);
resume(f=f,g=g,h=h,k=k);
endfunction
