function [xk,ukp1]=gpeche(uk,pasg)
// for a control law uk
// computes the associated trajectory xk
// prints the value of the cost
// computes a new control value
//!
// Copyright Inria, Enpc
[xk,pk]=equad_peche(uk);
tk=(1/(npts-1))*(0:(npts-1));
xset("window",1);
plot2d(tk',uk',style=1,leg="control");
x0=30;
gcout = sum( uk.*xk-c*uk)/npts;
ppenco= gcout-ppen*(xk(npts)-x0)^2;
printf(" gain %7.2f\n",gcout);
printf(" penalized gain %7.2f\n",ppenco);
grad = xk-c*ones(size(xk)) - pk.*xk;
//gradient projected on [0,umax]
umax=10;
ukp1=max(min(uk+ pasg*grad,umax*ones(1,npts)),zeros(1,npts));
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
pdot=-p*(10*( 1 -2*traj_peche(t)/K) - peche(t)) - peche(t);
endfunction

function [xk,pk]=equad_peche(uk)
//[xk,pk]=equad_peche(uk)
// for a control law uk on [0,1], computes the trajectory xk
// of the fish population and the adjoint state pk
// at the npts points of a regular grid.
// global variables :
// npts : number of points
// K    : carrying capacity
// ppen : penalization of the final state (target x0=30)
// xini : initial population (30 if not defined)
//!
if ~exists('xini') then xini=30;end
tk=(0:(npts-1))/(npts-1);
xk=ode(xini,0,tk,pop,rtol=1.e-6,atol=1.e-8);
// final condition of the adjoint equation
pf=-2*ppen*(xk(npts)-30);
// backward integration
pk=ode(pf,0,tk,pechez,rtol=1.e-6,atol=1.e-8);
pk=pk(npts:-1:1);
endfunction

function [zdot]=pechez(s,z)
//[zdot]=pechez(s,z)
// adjoint equation written for z(s)=p(1-s)
//!
zdot=-pechep(1-s,z);
endfunction

function [xt]=traj_peche(t)
//[xt]=traj_peche(t)
// piecewise constant approximation of the trajectory xk
//!
xt=xk(min(max(int(t*npts),1),npts));
endfunction
