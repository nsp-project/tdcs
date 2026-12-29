function [macr]=obscont1(sysn)
//[macr]=obscont1(sysn)
//
//returns the observer-controller system built from the system
//sysn linearized around (xe,ue)
//
// sysn : string giving the name of the system to be controlled
// gaincom,gainobs : column vectors of the requested gains
//
// Returns : a new function giving the observer-controller system
// [x1dot]=macr(t,x1,abr,pas,n)
//    x1=[x;xchap],
// before calling it a noise vector named br must be created
// the created function also looks up in the global environment
// the values of (xe,ue), the equilibrium point
//   f,g,h the matrices of the linearized system
//   l and k  the two gain matrices
// example :
//    pas=10;n=200;
//    br=rand(1,n)
//    ode([x0;xchap0],0,pas*(0:n),rhs) with
//    function zdot=rhs(t,z); zdot=macr(t,z,1.0,pas,n);endfunction
//!
// Copyright Inria, Enpc
  code=["function [zdot]=macr(t,z,abr,pas,n)";
	"u=ue-k(1)*(z(3)-xe(1))-k(2)*(z(4)-xe(2))";
	"ff_brui=abr*br(int(min(t/pas+1,n)))";
	"y=h(1)*z(1)+h(2)*z(2)+ff_brui";
	"xdot="+sysn+"(t,z(1:2),u)";
	"xdot1=f*(z(3:4)-xe) +g*(u-ue)-l*(h*z(3:4)-y)";
	"zdot=[xdot;xdot1]";
	"endfunction"];
  execstr(code);
endfunction
