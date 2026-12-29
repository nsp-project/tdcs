function [xk,ukp1]=gpeche(uk,pasg)
// for a control law uk
// computes the associated trajectory xk
// prints the value of the cost
// computes a new control value
//!
// Copyright Inria, Enpc
[xk,pk]=equad(uk);
tk=(1/(npts-1))*(0:(npts-1));
xset("window",1);
plot2d(tk',uk',style=1,leg="control");
x0=30;
gcout = sum( uk.*xk-c*uk);
ppenco= gcout-ppen*(xk(npts)-x0)^2;
printf(" gain %7.2f\n",gcout);
printf(" penalized gain %7.2f\n",ppenco);
grad = xk-c*ones(size(xk)) - pk.*xk;
//gradient projected on [0,umax]
umax=10;
ukp1=max(min(uk- pasg*grad,umax*ones(1,npts)),zeros(1,npts));
endfunction

function [ut]=peche(t)
//[ut]=peche(t)
// the piecewise constant control law u(t)
// built on the discrete control law uk
//!
ut=uk(min(max(int(t*npts),1),size(uk,'c')));
endfunction

function [pdot]=pechep(t,p)
//[pdot]=pechep(t,p)
//adjoint equation
//!
pdot=-p*(10*( 1 -2*traj(t)/K) - peche(t)) - peche(t);
endfunction
