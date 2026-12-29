function []=comric(q1,q2,r)
//[]=comric(q1,q2,r)
// pi is the solution of the stationary Riccati equation
// f'*pi+pi*f+ q*eye(2)-pi*g*(1/r)*g'*pi=0
// used to compute the control gain r^-1*g'*pi.
// here q and r are the weighting matrices of a quadratic
// cost function.
//!
// Copyright Inria, Enpc
p=riccati(f,(1/r)*g*g',[q1,0;0,q2],'c');
resume(k=(1/r)*g'*p);
endfunction
