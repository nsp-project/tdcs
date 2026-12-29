function []=obsric(q1,q2,r)
//[]=obsric(q1,q2,r)
// p is the solution of the stationary Riccati equation
// f*p+p*f'+ q*eye(2)-(1/r)*p*h'*h*p=0
// used to compute the observer gain r^-1*p*h', which is
// the Kalman filter gain.
// here q is the variance of the state noise,
//      r the variance of the measurement noise.
//!
// Copyright Inria, Enpc
p=riccati(f',(1/r)*h'*h,[q1,0;0,q2],'c');
resume(l=(1/r)*p*h');
endfunction
