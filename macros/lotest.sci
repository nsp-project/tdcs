function []=lotest(f_l,odem,xdim,npts,pinit)
//[]=lotest(f_l,[odem,xdim,npts,pinit])
// Integration of the lorenz system 
//!
// Copyright Inria, Enpc
if nargin <=3, npts=[1000,0.01],end;
if nargin <=2 then xdim=[-20,20,-30,30,0,50];end;
if nargin <=1, odem='default';end;
if nargin <=0, f_l=lorenz;end
if ~exists('sig') then ilo(); end
x_message(["Integration of the lorenz equation";
          "1.e-8[1;1;1] is a good initial point"]);
p3d_ylast=[1;1;1]*1.e-8;
if nargin <=4 then
  portr3d(f_l,odem,xdim,npts);
else
  portr3d(f_l,odem,xdim,npts,pinit);
end
endfunction

function [y]=lorenz(t,x)
//[y]=lorenz(t,x)
// The lorenz system 
//!
y=[ sig*(x(2)-x(1));
    ro*x(1) - x(2) - x(1)*x(3);
    -Beta*x(3)+x(1)*x(2)];
endfunction

function []=ilo(sig,ro,Beta)
//[]=ilo([sig,ro,Beta])
// Set the parameters sig, ro and Beta
// default values are used when no argument is given
//!
if nargin==0 then sig=10;ro=28;Beta=8/3;end
resume(sig=sig,ro=ro,Beta=Beta);
endfunction

function []=ilof(sig,ro,Beta)
//[]=ilof([sig,ro,Beta])
// same as ilo (the Fortran version of lorenz does not exist in nsp)
//!
if nargin==0 then sig=10;ro=28;Beta=8/3;end
resume(sig=sig,ro=ro,Beta=Beta);
endfunction
