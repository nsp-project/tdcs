function []=systems()

// Copyright Inria, Enpc

endfunction

function [xdot]=bioreact(t,x)
//[xdot]=bioreact(t,x)
// bioreactor model
//   x(1): biomass concentration
//   x(2): sugar concentration
//!
xdot=[ mu_td(x(2))*x(1)- debit*x(1);
      -k*mu_td(x(2))*x(1)-debit*x(2)+debit*x2in];
endfunction

function [y]=mu_td(x)
//[y]=mu_td(x)
// mu : specific growth rate
//!
y=x/(1+x);
endfunction

function [xdot]=compet(t,x,u)
//[xdot]=compet(t,x,[u]) u is optional
// A competition model
// x(1),x(2) two populations living on the same resource
// 1/u is the level of the resource (1 by default)
// e.g. two strains of yeast
// e.g. crustaceans on an alga
//!
if nargin==2 then u=1;end
xdot=[ ppr*x(1)*(1-x(1)/ppk) - u*ppa*x(1)*x(2);
       pps*x(2)*(1-x(2)/ppl) - u*ppb*x(1)*x(2)];
endfunction

function [f,g,h,linsy]=lincomp(ue)
//[f,g,h,linsy]=lincomp(ue)
// gives the matrices f,g and h of the compet model with output
// linearized around the equilibrium point given by equilcom(ue).
// the output y is the first component x(1) of the system.
// linsy : function giving the dynamics of the tangent linear
// system
//!
[f,g,linsy]=tangent('compet',equilcom(ue),ue);
h=[1,0];
endfunction

function [xe]=equilcom(ue)
//[xe]=equilcom([ue])
// computes an equilibrium point of the compet system
// for a resource level ue (1 by default)
//!
if nargin==0 then ue=1;end
mat=[ ppr/ppk , ue*ppa; ue*ppb , pps/ppl ];
cte=[ppr;pps];
xe= inv(mat)*cte;
endfunction

function [xdot]=cycllim(t,x)
//[xdot]=cycllim(t,x)
//-----------------------------------
// xdot=a*x+qeps(1-||x||**2)x
//------------------------------------
//!
xdot= [ 0 ,-1 ; 1 , 0]*x+ qeps*(1-(x'*x))*x;
endfunction

function [xdot]=linear(t,x)
//[xdot]=linear(t,x)
// linear : a linear system 
// alin must be set as a global variable before calling ode.
//!
xdot=alin*x;
endfunction

function [xdot]=linper(t,x)
//[xdot]=linper(t,x)
//-----------------------------------
// linear system with a quadratic
// perturbation
//------------------------------------
//!
xdot= alin*x+(1/2)*qeps*[(x')*q1linper*x;(x')*q2linper*x]+rlinper;
endfunction

function [xdot]=pop(t,x)
//[xdot]=pop(t,x)
// dynamics of the fish population
//!
xdot= 10*x*(1-x/K)- peche(t)*x;
endfunction

function [xdot]=p_p(t,x,u)
//[xdot]=p_p(t,x,[u])
// A predator-prey model with insecticide
// x(1) : the prey (harmful insect)
// x(2) : the predator (a nice insect)
// u    : death rate due to the insecticide,
//        which acts on both the prey and the predator
//        u=0 by default (no insecticide)
//!
if nargin==2 then u=0;end
xdot=[ p_ppr*x(1)*(1-x(1)/p_ppk) - p_ppa*x(1)*x(2) - u*x(1);
      -p_ppm*x(2)             + p_ppb*x(1)*x(2) - u*x(2)];
endfunction

function [xe]=equilpp(ue)
//[xe]=equilpp([ue])
// computes an equilibrium point xe of the p_p system
// for the constant control ue chosen when calling the function
//  ue=0 by default
//!
if nargin==0 then ue=0;end
x1=(p_ppm+ue)/p_ppb;
xe=[x1; (p_ppr*(1-x1/p_ppk)-ue)/p_ppa];
endfunction

function [xdot]=lincom(t,x,k)
// linear system controlled by a
// linear state feedback (u=-k*x)
//!
xdot= lic_a*x +lic_b*(-k*x);
endfunction
