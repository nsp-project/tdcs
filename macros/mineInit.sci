function []=mineInit()
// Initializes the data of
// lab session 3
//!
// Copyright Inria, Enpc
n1=30;
n2=40;
resume(n1=n1,n2=n2,te=n2/2,xe=n1/2,k0=1,kc=0.01);
endfunction

function [cout,feed]=mine(n1,n2,uvect)
//[cout,feed]=mine(n1,n2,uvect)
// optimal extraction of an ore from an open pit mine
// moving forward step by step (k=1,2,...,n2) and taking
// at abscissa k+1 the slice of depth x(k+1)
// by a control u starting from the depth x(k)
// at abscissa k.
//
// the problem is solved by dynamic programming,
// computing the optimal control which maximizes the criterion :
//
//   -- n2-1
//   \
//   /        f(x(k),k) + V_F(x,n2)
//   -- k=1
//  with : x(k+1)=x(k) + u
//  x(k) is the depth of the mine at abscissa k (x=1
//      is the ground level)
// the instantaneous gain f(i,k) is the profit obtained
//      when digging depth i at abscissa k
//  V_F(i,n2) is a final cost meant to force the final state
//       to be 1 (to get out of the mine ...)
//       V_F(i,n2) is -10000 at all points i\ne1 and 0
//       for i=1
//
// the program mine needs
//    n1    : the state is discretized with n1 points
//	      1 is the air
//	      2:n1+1 from the ground to the bottom
//	      n1+2 forbidden area
//    n2    : number of steps
//    uvect : row vector of the discrete values that u can
//          take (3 values, go up, go down or go straight)
// and the program mine returns two matrices
//    cout(n1,n2) : values of the Bellman function
//    feed(n1,n2) : values of the control to apply
//          when the state goes from 1 to n1 and
//          the step from 1 to n2.
//    n1    : the state is discretized with n1 points
//	      two fictitious layers are added in the computation,
//	      the air at 1 and the bottom of the mine at n1+2
//	      1 is the air
//	      2:n1+1 from the ground to the bottom
//	      n1+2 forbidden area
//!
usize=size(uvect,'*');
xgr=1:(n1+2);
// array storing the Bellman function
cout=zeros(n1+2,n2);
// array storing the feedback u(x,t)
feed=zeros(n1+2,n2);
// Bellman function at the final time
penal=10000;
// The final cost is the cost at the exit point of the extraction area
// we obviously want this exit point to be at ground level
// so the cost is 0 at ground level and -inf elsewhere
cout(:,n2)=-penal*ones(n1+2,1);
cout(2,n2)=0;
// backward computation of the Bellman function and of the
// optimal control at time temp by the Bellman equation
for temp=n2:-1:2
  loc=zeros(usize,n1+2);
  for i=1:usize
    newx=min(max(xgr+uvect(i)*ones(size(xgr)),ones(size(xgr))),(n1+2)*ones(size(xgr)));
    v=cout(newx,temp)+ff_o(xgr,temp-1);
    loc(i,:)=v';
  end
  [mm,kk]=max(loc,'r');
  cout(:,temp-1)=mm(:);
  cout(1,temp-1)=-penal;
  cout(n1+2,temp-1)=-penal;
  u=uvect(kk);
  feed(:,temp-1)=u(:);
end
endfunction

function [y]=ff_o(x,t)
//[y]=ff_o(x,t)
// instantaneous gain appearing in the criterion of the
// program mine.
//
// for technical reasons the argument x must be a column
// vector and so is the output y.
// the output is y=[ ff_0(x(1),t),...ff_o(x(n),t)];
//!
xxloc=ones(size(x));
y=k0*(1-(t-te)^2/(n2^2))*xxloc - (x-xe*xxloc).^2/(n1^2) -kc*(x-1*xxloc);
y=y';
y(1:2)=[0;0];
endfunction

function []=showcost(n1,n2)
//[]=showcost(n1,n2)
// level curves of the instantaneous gain function (ff)
// x: abscissa (n2)
// y: depth    (n1)
//!
m=[];
for i=1:n2
  m=[m,ff_o(1:n1,i)];
end
contour2d(1:n2,1:n1,m',10);
endfunction

function []=trajopt(feed)
//[]=trajopt(feed)
// feed is the feedback matrix computed by mine
// trajopt computes and draws the optimal trajectory and
// control for the starting point (1,1)
//!
[n1,n2]=size(feed);
xopt=zeros(1,n2+1);
uopt=zeros(1,n2+1);
xopt(1)=2;
for i=2:(n2+1)
  xopt(i)=feed(xopt(i-1),i-1)+xopt(i-1);
  uopt(i-1)=feed(xopt(i-1),i-1);
end
plot2d2((1:n2+1)',-xopt',style=2,leg="optimal trajectory",rect=[1,-n1,n2+1,2]);
plot2d2((1:n2)',uopt(1:n2)',style=1,leg="optimal control",rect=[1,-n1,n2+1,2]);
endfunction
