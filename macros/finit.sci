function []=finit()
// Initializes the parameters of the
// moon landing problem
//k     : thrust acceleration of the rocket
//ga_mma : gravity acceleration on the moon
//umax  : maximum gas ejection rate
//mcap  : mass of the capsule
//cpen  : penalization of the final state in the cost function
//h0    : initial height
//v0    : initial velocity (negative when falling)
//m0    : initial mass (fuel + capsule)
//!
// Copyright Inria, Enpc
resume(k=100,ga_mma=1,umax=1,mcap=10,cpen=100,h0=5220,v0=-5,m0=100,tf=135);
endfunction

function [ukp1]=fuseegrad(niter,ukp1,pasg)
//[ukp1]=fuseegrad(niter,ukp1,pasg)
// niter : number of gradient iterations to perform starting
// from ukp1, an initial solution of size 135
// pasg  : the chosen gradient step
// the returned value is the last control law obtained.
// the optimum is obtained with ubang(135,50)
// (optimum of the non penalized problem)
//!
// graphic windows
for win=0:2
  xset("window",win);xclear();
end
// the final time is tf=
tf=135;
if size(ukp1,'c')<>tf then 
  printf("uk must be a (1,135) vector\n");
  return;
end
// gradient computations and plots
for i=1:niter
  [c,xk,pk,ukp1]=fcout(tf,ukp1,pasg);
  printf("Cost : %20.2f\n",c);
  printf("Rocket mass at tf : %20.2f\n",xk(3,tf));
  printf("height at tf   : %20.2f\n",xk(1,tf));
  printf("velocity at tf : %20.2f\n",xk(2,tf));
  tt=1:tf;
  xset("window",0);
  plot2d(tt',xk(1,:)',style=1,leg="Trajectory",rect=[1,0,tf,5200]);
  xset("window",1);
  plot2d(tt',xk(3,:)',style=1,leg="Mass evolution",rect=[1,mcap,tf,100]);
  xset("window",2);
  plot2d(tt',ukp1',style=1,leg="Control",rect=[1,-1,tf,2]);
end
endfunction

function [c,xk,pk,ukp1]=fcout(tf,uk,pasg)
//[c,xk,pk,ukp1]=fcout(tf,uk,pasg)
// for a control law uk
// computes the cost function to be minimized
// c = -m(tf)**2 + C*( h(tf)**2 + v(tf)**2)
// (we want to minimize the consumption and reach the target
// h=0 with zero velocity, obtained by penalization),
// the associated trajectory
// and also a new control law by a gradient method
//!
[xk,pk]=equad(tf,uk);
c= - xk(3,tf)^2 +cpen*(xk(1,tf)^2 +xk(2,tf)^2);
for tt=tf:-1:1
  if xk(3,tt) >= mcap then ts=tt;break;end
end
grad = k*pk(2,1:ts)./xk(3,1:ts) -pk(3,1:ts);
//gradient projected on [0,umax]
ukp1=max(min(uk- pasg*grad,umax*ones(1,tf)),zeros(1,tf));
endfunction

function [xdot]=fusee(t,x)
//[xdot]=fusee(t,x)
// dynamics of the rocket
//!
xd= x(2);
if x(3)<= mcap then
  md=0;
  yd= -ga_mma;
else
  md= -pousse(t);
  yd= k*pousse(t)/x(3)-ga_mma;
end
xdot=[xd;yd;md];
endfunction

function [zdot]=fuseep(t,z)
//[pdot]=fuseep(t,p)
//adjoint equation
//modified so that it can be integrated with an initial
// condition instead of a final one
// it is the equation of z(t)=p(tf-t)
//!
xloc=traj(tf-t);
if xloc <= mcap then
  zdot= [ z(2); 0 ; 0];
else
  zdot= [ z(2); -k*z(3)*pousse(tf-t)/(xloc^2); 0];
end
endfunction

function [ut]=pousse(t)
//[ut]=pousse(t)
// the piecewise constant control law u(t)
// built on the discrete control law uk
//!
ut=uk(min(max(int(t),1),size(uk,'c')));
endfunction

function [uk]=ubang(tf,tcom)
//[uk]=ubang(tf,tcom)
// generates a bang-bang law equal to 0 from 0 to tcom
// and to 1 from tcom to tf
//!
uk=zeros(1,tf);
uk(tcom:tf)=ones(1,tf-tcom+1);
endfunction

function []=sfusee(tau)
//[]=sfusee(tau)
// computes the trajectory of the rocket under
// a bang-bang control
// tau is the switching date, tau in [1,tf]
// tau is the date at which the engine is started
// to brake the fall
// global variables :
// h0 : the initial height
// v0 : the initial velocity (negative when falling)
// m0 : the initial mass (capsule + fuel)
// tf : the integration horizon
//!
// First phase : free fall
n=20;
t=(1:n)*tau/n;
m=m0*ones(1,n);
v=-ga_mma*t+v0*ones(1,n);
h=-ga_mma*(t.*t)/2 +  v0*t + h0*ones(1,n);
m=[m0,m];
v=[v0,v];
h=[h0,h];
t=[0,t];
// Second phase : full throttle braking
n1=40;
ind1=0:(n1-1);
t1= ind1*tf/(n1-1) +tau* ((n1-1)*ones(1,n1)-ind1)/(n1-1);
m1=( m0+umax*tau)*ones(1,n1) -umax*t1;
m1=max(m1,mcap*ones(1,n1));
v1= - ga_mma*t1+ v0*ones(1,n1) -k *log( m1/m0);
h1= - ga_mma*(t1.*t1)/2 +  v0*t1 + (h0-k*tau)*ones(1,n1)...
      +(k/umax)*m1.*log(m1/m0)+k*t1;
m=[m,m1];
v=[v,v1];
h=[h,h1];
t=[t,t1];
// to be checked : indices for which h is negative (m2==2)
[hm,m2]=max(h,zeros(size(h)));
ialu=find(m2==2);
if ~isempty(ialu) then
  ialu=ialu(1);
  printf(" Landing date     %7.2f\n",t(ialu));
  printf(" Landing mass     %7.2f\n",m(ialu));
  printf(" Landing velocity %7.2f\n",v(ialu));
else 
  printf("No landing\n");
end
// Plot
xset("window",0);
xclear();
plot2d(t',h',style=1,leg="distance to the ground",rect=[0,0,tf,max(h)]);
xset("window",1);
xclear();
plot2d([t;t]',[v;0*v]',style=[1,1],leg="rocket velocity (ascending if > 0)@0");
//search of the date of arrival on the ground
endfunction

function [xk,pk]=equad(tf,uk)
//[xk,pk]=equad(tf,uk)
// for a control law u(t) stored in uk, computes the associated
// trajectory xk and the adjoint state pk
//!
xk=ode([5220;-5;100],1,1:tf,fusee,rtol=0.01,atol=0.01);
// final conditions of the adjoint equation
// in fact we minimize -m(tf)**2+...
pk=ode([2*cpen*xk(1,tf);2*cpen*xk(2,tf);-2*xk(3,tf)],1,1:tf,fuseep,rtol=0.01,atol=0.01);
pk=pk(:,tf:-1:1);
endfunction

function [xt]=traj(t)
//[xt]=traj(t)
// piecewise constant approximation of the evolution of the mass
// built on xk : discrete trajectory.
//!
xt=xk(3,max(int(t),1));
endfunction
