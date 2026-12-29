function []=boucle(fch,abruit,xdim,npts,farrow)
// Copyright Inria, Enpc
if nargin<=4 then farrow='f';end
if ~exists('bcl_npts') then bcl_npts=['100';'0.1'];end
if ~exists('bcl_xdim') then bcl_xdim=['-1';'-1';'1';'1'];end
if nargin<=3 then
  // interactive dialog for  integration points 
  rep=x_mdialog('Requested points and step ',['n points';'step'],bcl_npts);
  if ~isempty(rep) then bcl_npts=rep;end
  npts=evstr(bcl_npts');
else 
  bcl_npts=string(npts(:));
end
if nargin <= 2 then
  // interactive dialog for graphics boundaries
  rep=x_mdialog('Graphic boundaries',['xmin';'ymin';'xmax';'ymax'],bcl_xdim);
  if ~isempty(rep) then bcl_xdim=rep;end
  xdim=evstr(bcl_xdim');
else 
  bcl_xdim=string(xdim(:));
end 
// Test on the frame 
if xdim(3) <= xdim(1) then printf("Error:  xmin < xmax\n");return;end
if xdim(4) <= xdim(2) then printf("Error:  ymin < ymax\n");return;end

if nargin <=1 then abruit=0.0;end

br=sqrt(abruit)*randn(1,npts(1)+1);
abr=abruit;
if type(fch,'short')=='s' then
  // 'bcomp' : the observed and controlled competition model
  if fch<>'bcomp' then error('boucle: unknown system '+fch); end
  fch=obscont1('compet');
  abr=1; // the noise br is already scaled
end
xset("window",0);xselect();xclear();
if exists('xe') && exists('ue') then
  plot2d(xe(1),xe(2),style=-2,leg='equilibrium point for ue='+string(ue),rect=xdim);
else 
  plot2d(xdim(1),xdim(2),style=0,rect=xdim);
end
ylast=(1/2)*[xdim(3)+xdim(1),xdim(4)+xdim(2)]';
ylast=[ylast;ylast];
// Loop on the initial points
go_on=%t;
while go_on
  ftest=1;
  while ftest==1
    xset("window",0);xselect();
    n=x_choose(['New initial points (x0 and xchap0)';'Continue ode';'Quit'],"Choose ");
    n=n-1;
    if n==-1 || n==2 then go_on=%f; break; end
    if n==0 then
      while %t
        [i,x,y]=xclick(); 
        if i==-100 then return;end
        if or(i==[0 1 2 3 4 5]) then break;end
      end
      x0=[x,y];
      while %t
        [i,x,y]=xclick(); 
        if i==-100 then return;end
        if or(i==[0 1 2 3 4 5]) then break;end
      end
      xchap0=[x,y];
      fullx0=[x0,xchap0]';
    end
    if n==1 then fullx0=ylast;end
    [ftest,ylast]=desorb1(fullx0,npts,fch,abr,xdim);
    if ftest==1 then x_message('Initial value out of boundaries');end
  end
end
resume(bcl_xdim=bcl_xdim,bcl_npts=bcl_npts);
endfunction

function [res,ylast]=desorb1(x0,n1,fch,abr,xdim)
//[res,ylast]=desorb1(x0,n1,fch,abr,xdim)
//!
function zdot=desorb1_rhs(t,z)
  zdot=fch(t,z,abr,n1(2),n1(1));
endfunction
res=0;
printf("Computing\n");
tcal=n1(2)*(0:n1(1));
xxx=ode(x0,0,tcal,desorb1_rhs);
ylast=xxx(:,$);
nn2=size(tcal,'*');
comcom=-k*(xxx(3:4,:)-xe*ones(1,nn2));
//time evolution of the second component of the state and of
//its estimate (observer)
xset("window",1);xbasc();
plot2d([tcal;tcal]',xxx([2,4],:)',style=[1,2],...
       leg="x2(t) @observer of x2(t)",rect=[0,xdim(2),n1(1)*n1(2),xdim(4)]);
xset("window",2);xbasc();
//--- The controller 
plot2d(tcal',comcom',style=1,leg="Linear controller (deviation from ue)");
xset("window",0);
//--- phase portrait 
plot2d(xxx([1,3],:)',xxx([2,4],:)',style=[1,2],leg="(x1,x2)@observer ",rect=xdim);
endfunction
