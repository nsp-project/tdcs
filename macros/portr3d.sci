function []=portr3d(fch,odem,xdim,npts,pinit)
//[]=portr3d(f,odem,[xdim,npts,pinit])
// Copyright Inria, Enpc
if ~exists('p3d_xdim') then p3d_xdim=['0';'1';'0';'1';'0';'1'];end
if ~exists('p3d_npts') then p3d_npts=['100';'0.1'];end
xselect();
// minimal calling sequence
if nargin<=1 then odem='default';end
//Interactive version
if nargin <= 2 then
  rep=x_mdialog('Graphic boundaries',...
                ['xmin';'xmax';'ymin';'ymax';'zmin';'zmax'],p3d_xdim);
  if ~isempty(rep) then p3d_xdim=rep;end
  xdim=evstr(p3d_xdim);xdim=xdim';
  // Test on the frame
  if xdim(2) <= xdim(1) then printf("Error:  xmin < xmax\n");return;end
  if xdim(4) <= xdim(3) then printf("Error:  ymin < ymax\n");return;end
  if xdim(6) <= xdim(5) then printf("Error:  zmin < zmax\n");return;end
end
if nargin<=3 then
  rep=x_mdialog('Requested points and step ',['n points';'step'],p3d_npts);
  if ~isempty(rep) then p3d_npts=rep;end
  npts=evstr(p3d_npts);npts=npts';
end
if exists('p3d_ylast') then
  ylast=p3d_ylast;
else
  ylast=(1/2)*[xdim(2)+xdim(1),xdim(4)+xdim(3),xdim(6)+xdim(5)]';
end
if nargin<=4 then
  // Loop on the initial points
  go_on=%t;
  while go_on
    ftest=1;
    while ftest==1
      n=x_choose(['New initial point';'Continue ode';'Quit'],"Choose ");
      n=n-1;
      if n==-1 || n==2 then go_on=%f; break; end
      if n==0 then
        x0=[string(ylast(1));string(ylast(2));string(ylast(3))];
        rep=x_mdialog(['Initial value inside the boundaries ';...
                       '['+ catenate(string(xdim),sep=" ")+']'],...
                      ['x0';'y0';'z0'],x0);
        if ~isempty(rep) then x0=rep;end
        x0=evstr(x0);
      end
      if n==1 then x0=ylast;end
      [ftest,ylast]=desorb3d(odem,x0,npts,fch,xdim);
      if ftest==1 then x_message('Initial value out of boundaries');end
    end
  end
else
  // No question version
  [res,ylast]=desorb3d(odem,pinit,npts,fch,xdim);
  if res==1 then printf("Points outside the frame removed\n");end
end
resume(p3d_xdim=p3d_xdim,p3d_npts=p3d_npts);
endfunction

function [res,ylast]=desorb3d(odem,x0,n1,fch,xdim)
//[res,ylast]=desorb3d(odem,x0,n1,fch,xdim);
// Computes and draws the orbits for the starting points
// given in x0
// checks that the starting points are inside the frame. The
// returned value is 1 if one of the points is outside
// also returns in ylast the last point of the last
// trajectory
//!
res=0;
ylast=x0(:,$);
for i=1:size(x0,'c')
  ftest=1;
  if x0(1,i) > xdim(2) then ftest=0;end
  if x0(1,i) < xdim(1) then ftest=0;end
  if x0(2,i) > xdim(4) then ftest=0;end
  if x0(2,i) < xdim(3) then ftest=0;end
  if x0(3,i) > xdim(6) then ftest=0;end
  if x0(3,i) < xdim(5) then ftest=0;end
  if ftest==0 then
    res=1;
    ylast=x0(:,i);
  else
    printf("Running ode\n");
    tcal=n1(2)*(0:n1(1));
    if odem=='discrete' then
      y=x0(:,i);
      for j=1:n1(1)
        y(:,j+1)=fch(tcal(j),y(:,j));
      end
    elseif odem=='default' then 
      y=ode(x0(:,i),0,tcal,fch);
    else
      y=ode(x0(:,i),0,tcal,fch,type=odem);
    end
    n11=size(y,'c');
    // the trajectory is cut at the stopping time T
    // T: time at which the boundary of the frame is reached
    [mi1,ki1]=min(y(1,:),xdim(2)*ones(1,n11));
    [ma1,ka1]=max(y(1,:),xdim(1)*ones(1,n11));
    k1=max(ki1,ka1);
    [mi2,ki2]=min(y(2,:),xdim(4)*ones(1,n11));
    [ma2,ka2]=max(y(2,:),xdim(3)*ones(1,n11));
    k2=max(ki2,ka2);
    [mi3,ki3]=min(y(3,:),xdim(6)*ones(1,n11));
    [ma3,ka3]=max(y(3,:),xdim(5)*ones(1,n11));
    k3=max(ki3,ka3);
    [m11,k11]=max(k1);
    [m22,k22]=max(k2);
    [m33,k33]=max(k3);
    if k11==1 then k11=n11;end
    if k22==1 then k22=n11;end
    if k33==1 then k33=n11;end
    kf=min([k11,k22,k33]);
    if kf==1 then kf=n11;end
    param3d(y(1,1:kf),y(2,1:kf),y(3,1:kf),theta=60,alpha=45,leg="X@Y@Z",...
            flag=[1,3],ebox=xdim);
    ylast=y(:,kf);
  end
end
endfunction
