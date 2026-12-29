function [y]=recur(x0,var,k,n)
//[y]=recur(x0,var,k,n)
// bilinear recurrence equation
// x(i+1)=-x(i)*(k + sqrt(var)*br(i))
// starting from x0 and
// driven by a Gaussian noise of variance var.
//
// the program draws the trajectory and
// returns the empirical Lyapunov exponent y
// ( x(i) is close to exp(y*i) )
//!
// Copyright Inria, Enpc
br=randn(1,n);
x=ones(1,n);
x(1)=x0;
for i=2:n-1
  x(i+1)=-x(i)*(k+sqrt(var)*br(i));
end
xbasc();
plot2d((1:n)',x',style=-1,leg=" suite x(n)",rect=[0,-10,n,10]);
y=log(abs(k*ones(size(br))+sqrt(var)*br));
y=sum(y)/n;
endfunction
