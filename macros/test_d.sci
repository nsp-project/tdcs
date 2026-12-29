function [f1,f2]=test_d(ue)
//[f1,f2]=test_d(ue)
// f1 is the dynamics linearized
//around the equilibrium point given by equilcom(ue)
//of the previous observer-controller system (see simulcomp)
// f2 is the theoretical value of f1 (see the course)
//!
// Copyright Inria, Enpc
function zdot=test_d_f(z,vv)
  u=1-k*z(3:4);
  xdot=[ ppr*z(1)*(1-z(1)/ppk) - u*ppa*z(1)*z(2);
         pps*z(2)*(1-z(2)/ppl) - u*ppb*z(1)*z(2)];
  xdot1 = (f-l*h-g*k)*z(3:4) + l*(z(1)-xe(1));
  zdot=[xdot;xdot1];
endfunction
xe=equilcom(ue);
f1=lin_fd(test_d_f,[xe;0;0],0);
f2=[ f, -g*k; l*h, f-l*h-g*k];
endfunction
