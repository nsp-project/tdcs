function []=artest(f_l,odem,xdim,npts)
//[]=artest(f_l,[odem,xdim,npts])
// Integration of the Arnold system
//!
// Copyright Inria, Enpc
if nargin <=3, npts=[100,1],end;
if nargin <=2  then xdim=100*[-1,1,-1,1,-1,1];end;
if nargin <=1, odem='default';end;
if nargin <=0, f_l=arnold;end
x_message(["Integration of the arnold equation";
          "[20;2;2] is a good initial point"]);
portr3d(f_l,odem,xdim,npts);
endfunction

function [xdot]=arnold(t,x)
//[xdot]=arnold(t,x)
// an example of dynamical system with chaotic behaviour
// due to arnold. The coefficients can be changed with iarf
//!
if exists('arnold_aa') then aa=arnold_aa; else aa=ones(1,6); end
xdot=[ aa(1)*cos(x(2)) + aa(2)*sin(x(3));
       aa(3)*cos(x(3)) + aa(4)*sin(x(1));
       aa(5)*cos(x(1)) + aa(6)*sin(x(2))];
endfunction

function []=iarf(aa)
//[]=iarf([aa])
// Set the parameters aa(6) of the Arnold equation
//      ydot(1)=aa(1)*cos(y(2)) +aa(2)*sin(y(3))
//      ydot(2)=aa(3)*cos(y(3)) +aa(4)*sin(y(1))
//      ydot(3)=aa(5)*cos(y(1)) +aa(6)*sin(y(2))
// default values are used when no argument is given
//!
if nargin==0, aa=ones(1,6);end
resume(arnold_aa=aa);
endfunction
