function integr=logr(k,var)
// integr=logr(k,var)
// theoretical computation of the Lyapunov exponent y
//!
// Copyright Inria, Enpc
function y=logr_f(x)
  y=log(abs(k+x))*exp(-x^2/(2*var));
endfunction
integr=intg(-100,100,logr_f);
endfunction
