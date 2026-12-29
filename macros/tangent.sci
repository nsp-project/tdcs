function [f,g,newm]=tangent(nl_sys,xe,ue)
//[f,g,newm]=tangent(ff,xe,[ue])
// linearizes around the equilibrium point (xe,ue)
// the vector field of the dynamical system defined by xdot=ff(t,x,[u])
// (assumed in fact autonomous)
// Arguments :
//    ff : string giving the name of the system to linearize
//    x0 : column vector
//    u0 : constant, possibly absent when there is no control
//
// Returned values :
//   f, g : two matrices which characterize the linearized
//     dynamical system -> dxdot=f.dx + g.du
//     when there is no control g is zero
//   newm : a function [y]=newm(t,x,u) which gives the dynamics
//     of the linear system obtained. (newm(t,xe,ue)=0)
//
//!
// Copyright Inria, Enpc
if type(nl_sys,'short')=='s' then //the name of the function
  execstr('nl_sys='+nl_sys);
end
with_u= nargin==3;
if with_u then
  function xdot=tangent_f(x,u); xdot=nl_sys(0,x,u); endfunction
else
  ue=0;
  function xdot=tangent_f(x,u); xdot=nl_sys(0,x); endfunction
end
if norm(tangent_f(xe,ue)) >= 1.e-4 then
  error(' xe is not an equilibrium point!');
end
[f,g]=lin_fd(tangent_f,xe,ue);
code=["function xdot=newm(t,x,u)";
      "if nargin<=2 then u=0;end";
      sprintf("f=[%.17g,%.17g;%.17g,%.17g]",f(1,1),f(1,2),f(2,1),f(2,2));
      sprintf("g=[%.17g;%.17g]",g(1),g(2));
      sprintf("xdot=f*(x-[%.17g;%.17g])+g*(u-(%.17g))",xe(1),xe(2),ue);
      "endfunction"];
execstr(code);
endfunction

function [A,B]=lin_fd(fun,x,u)
// jacobians of fun(x,u) by centered differences
// (replaces the lin function of Scilab)
x=x(:);
u=u(:);
n=size(x,'*');
m=size(u,'*');
A=zeros(n,n);
B=zeros(n,m);
for j=1:n
  e=zeros(n,1);
  e(j)=1.e-6*max(1,abs(x(j)));
  A(:,j)=(fun(x+e,u)-fun(x-e,u))/(2*e(j));
end
for j=1:m
  e=zeros(m,1);
  e(j)=1.e-6*max(1,abs(u(j)));
  B(:,j)=(fun(x,u+e)-fun(x,u-e))/(2*e(j));
end
endfunction
