function []=BInit()
// Initializes the data of
// lab session 3
//!
// Copyright Inria, Enpc
resume(n1=10,n2=10,n3=10);
endfunction

function [VB,feed]=Bellman(n1,n2,n3,uvect)
//  Bellman function
//  state of dimension (n1,n2), time n3
//   -- n3-1
//   \
//   /        L_b(x(k),u,k) +VB_f(x1,x2,n3)
//   -- k=1
//  with : x(k+1)=f_b(x(k),u)
//
// L_b(x,u,k) is the instantaneous gain.
// VB_f(x,k) is a final cost (i.e. the value of the Bellman function at
// the final time)
// uvect is a vector giving the possible discrete controls
// used in f_b and L_b.
//!
usize=size(uvect,'*');
ietatmax=n1*n2;
// array storing the Bellman function
VB=zeros(ietatmax,n3);
// array storing the feedback u(x,t)
feed=zeros(ietatmax,n3);
// Bellman function at the final time
penal=10000;
for i=1:n1
  for j=1:n2
    cout(i+n1*(j-1),n3)=VB_f(i,j,n3);
  end
end
// backward computation of the Bellman function and of the
// optimal control at time temp by the Bellman equation
for temp=n3:-1:2
  for i=1:n1
    for j=1:n2
      loc=zeros(1,usize);
      for l=1:usize
        [i1,j1]=f_b(i,j,uvect(l),temp);
        loc(l)=VB(i1+n1*(j1-1),temp)+L_b(i,j,uvect(l),temp-1);
      end
      [mm,kk]=max(loc);
      VB(i+n1*(j-1),temp-1)=mm;
      feed(i+n1*(j-1),temp-1)=kk;
    end
  end
end
endfunction

function [y]=L_b(i,j,u,t)
y=0.5*u^2 -(i-5)^2 - (j-5)^2;
endfunction

function [y]=VB_f(i,j,t)
y= (i-10)^2 +(j-10)^2;
endfunction

function [i1,j1]=f_b(i,j,u,t)
i1=min(max(i+u,1),n1);
j1=min(max(i+j-2*u,1),n2);
endfunction

function [x1opt,x2opt]=OptTraj(i0,j0,feed)
// optimal Trajectory for initial point (i0,j0)
//!
x1opt=i0*ones(1,n3);
x2opt=j0*ones(1,n3);
uopt=zeros(1,n3);
for i=2:n3
  uopt(i-1)=uvect(feed(x1opt(i-1)+n1*(x2opt(i-1)-1),i-1));
  print(uopt(i-1));
  [xx,yy]=f_b(x1opt(i-1),x2opt(i-1),uopt(i-1),i-1);
  x1opt(i)=xx;
  x2opt(i)=yy;
end
xset("window",0);
plot2d2((1:n3)',x1opt',style=2,leg="optimal trajectory",rect=[1,1,n3,n1]);
xset("window",1);
plot2d2((1:n3)',x2opt',style=2,leg="optimal trajectory",rect=[1,1,n3,n2]);
xset("window",2);
umin=min(uopt);
umax=max(uopt);
plot2d2((1:n3-1)',uopt(1:n3-1)',style=1,leg="optimal control",...
        rect=[1,umin-1,n3,umax+1]);
endfunction
