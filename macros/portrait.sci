function []=portrait(fch,varargin,iso=%t)
// phase portrait
// portrait(fch,odem,xdim,npts,farrow,pinit,iso=%t), only fch is required
// iso=%f : do not use the same scale on both axes
// Copyright Inria, Enpc
xselect();
//addtitle(fch);
// number of positional arguments (nargin also counts iso=)
np=1+length(varargin);
if np>6 then error('portrait: too many arguments');return;end
odem='default';
if np>=2 then odem=varargin(1);end
if np>=3 then xdim=varargin(2);end
if np>=4 then npts=varargin(3);end
if np>=5 then farrow=varargin(4);end
if np>=6 then pinit=varargin(5);end
if ~exists('p_xdim') then p_xdim=['-1';'-1';'1';'1'];end
if ~exists('p_nxx') then p_nxx=['10';'10'];end
if ~exists('p_npts') then p_npts=['100';'0.1'];end
// Interactive version
style_d=1;
if odem == 'discrete' then
  style_d=x_choose(['solid line';'points'],'drawing option');
  style_d=min(-style_d,1);
end
if np <= 2 then
  rep=x_mdialog('Graphic boundaries',['xmin';'ymin';'xmax';'ymax'],p_xdim);
  if ~isempty(rep) then p_xdim=rep;end
  xdim=evstr(p_xdim');
  // Test on the frame
  if xdim(3) <= xdim(1) then printf("Error:  xmin < xmax\n");return;end
  if xdim(4) <= xdim(2) then printf("Error:  ymin < ymax\n");return;end
end
res=x_choose(['yes';'no'],'Do you also want to draw the vector field');
if res==1 then
  rep=x_mdialog('Number of grid points',['Nx';'Ny'],p_nxx);
  if ~isempty(rep) then p_nxx=rep;end
  nxx=evstr(p_nxx);
  nx=max(nxx(1),2);
  ny=max(nxx(2),2);
  nx=(0:(nx-1))/(nx-1);
  ny=(0:(ny-1))/(ny-1);
  nx=xdim(1)*(ones(size(nx))-nx)+xdim(3)*nx;
  ny=xdim(2)*(ones(size(ny))-ny)+xdim(4)*ny;
  fchamp(fch,0,nx,ny,rect=xdim,iso=iso);
else
  plot2d(0,0,style=0,strf="051",rect=xdim,iso=iso);
end
if np<=3 then
  rep=x_mdialog('Requested points and step ',['n points';'step'],p_npts);
  if ~isempty(rep) then p_npts=rep;end
  npts=evstr(p_npts');
end
ylast=(1/2)*[xdim(3)+xdim(1),xdim(4)+xdim(2)]';
if np<=4 then farrow='f';end
if np<=5 then
  //Loop on Initial points
  go_on=%t;
  while go_on
    ftst=1;
    while ftst==1
      n=x_choose(['New initial point';'Continue ode';'Quit'],"Choose ");
      n=n-1;
      if n==-1 || n==2 then go_on=%f; break; end
      if n==0 then
        while %t
          [i,x,y]=xclick();
          if i==-100 then return;end
          if or(i==[0 1 2 3 4 5]) then break;end
        end
        x0=[x,y];
      end
      if n==1 then x0=ylast';end
      [ftst,ylast]=desorb(odem,x0',npts,fch,farrow,xdim);
      if ftst==1 then x_message('Initial value out of boundaries');end
    end
  end
else
  // No question mode
  [res,ylast]=desorb(odem,pinit,npts,fch,farrow,xdim);
  if res==1 then printf("Points outside the frame removed\n");end
end
resume(p_xdim=p_xdim,p_npts=p_npts,p_nxx=p_nxx);
endfunction

function []=addtitle(fch)
// Adds known titles
//!
if type(fch,'short')=='s' then
  if fch=='bcomp' then xtitle("Observer-controlled competition model ",...
      "population 1 ","population 2 ");end
  if fch=='lcomp' then xtitle("Linearized observer-controlled competition model ",...
      "population 1 ","population 2 ");end
  return;
end
if fch.equal[linear] then xtitle("Linear system");end
if fch.equal[linper] then xtitle("Perturbed linear system ");end
if fch.equal[cycllim] then xtitle("System with limit cycle ");end
if fch.equal[bioreact] then xtitle("Bioreactor ","biomass ","sugar ");end
if fch.equal[lincom] then xtitle("Controlled linear system ");end
if fch.equal[p_p] then xtitle("Predator-prey model ","prey ","predators ");end
if fch.equal[compet] then xtitle("Competition model ","population 1 ","population 2 ");end
endfunction

function [res,ylast]=desorb(odem,x0,n1,fch,farrow,xdim)
// Used by portrait 
//!
res=0;
ylast=x0(:,$);
style=1;
if odem=='discrete' then style=style_d;end
for i=1:size(x0,'c')
  ftst=1;
  if x0(1,i) > xdim(3) then ftst=0;end
  if x0(1,i) < xdim(1) then ftst=0;end
  if x0(2,i) > xdim(4) then ftst=0;end
  if x0(2,i) < xdim(2) then ftst=0;end
  if ftst==0 then
    res=1;
    ylast=x0(:,i);
  else
    printf("Calling ode\n");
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
    [mi1,ki1]=min(y(1,:),xdim(3)*ones(1,n11));
    [ma1,ka1]=max(y(1,:),xdim(1)*ones(1,n11));
    k1=max(ki1,ka1);
    [mi2,ki2]=min(y(2,:),xdim(4)*ones(1,n11));
    [ma2,ka2]=max(y(2,:),xdim(2)*ones(1,n11));
    k2=max(ki2,ka2);
    [m11,k11]=max(k1);
    [m22,k22]=max(k2);
    if k11==1 then k11=n11;end
    if k22==1 then k22=n11;end
    kf=min(k11,k22);
    if kf==1 then kf=n11;end
    if farrow=='t' then
      plot2d4(y(1,1:kf)',y(2,1:kf)',style=style,rect=xdim);
    else
      plot2d(y(1,1:kf)',y(2,1:kf)',style=style,rect=xdim);
    end
    ylast=y(:,kf);
  end
end
endfunction
