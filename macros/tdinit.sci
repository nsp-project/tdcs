function []=tdinit()

// Copyright Inria, Enpc

tit=["bioreactor model (bioreact)";
 "competition model (compet)";
 "system with limit cycle (cycllim)";
 "linear system (linear)";
 "quadratic model (linper)";
 "linear system with a feedback (lincom)";
 "prey predator model (p_p)"];
ii=x_choose(tit," Systems Initialisation ");
// bioreactor
if ~exists('k') then k=2.0;end
if ~exists('debit') then debit=1.0;end
if ~exists('x2in') then x2in=3.0;end
// competition 
if ~exists('ppr') then ppr=1/100 ;end
if ~exists('ppa') then ppa=1/20000;end
if ~exists('pps') then pps=1/200 ;end
if ~exists('ppb') then ppb=1/10000 ;end
if ~exists('ppk') then ppk=1000 ;end
if ~exists('ppl') then ppl=500;end
if ~exists('ppm') then ppm=1/100;end
// linear 
if ~exists('alin') then alin=eye(2,2);end
// limit cycle 
if ~exists('qeps') then qeps=0.1;end
// quadratic  
if ~exists('q1linper') then q1linper=eye(2,2);end
if ~exists('q2linper') then q2linper=eye(2,2);end
if ~exists('rlinper') then rlinper=0.0;end
// linear and feedback
if ~exists('lic_a') then lic_a=eye(2,2);end
if ~exists('lic_b') then lic_b=[1;1];end
// pray predator 
if ~exists('p_ppr') then p_ppr=1/100 ;end
if ~exists('p_ppa') then p_ppa=1/20000;end
if ~exists('p_ppm') then p_ppm=1/100 ;end
if ~exists('p_ppb') then p_ppb=1/10000 ;end
if ~exists('p_ppk') then p_ppk=1000 ;end
select ii
case 1 then [k,debit,x2in]=ibio();
case 2 then [ppr,ppa,pps,ppb,ppk,ppl]=icompet();
case 3 then qeps=icycl();
case 4 then alin=ilinear();
case 5 then [alin,qeps,q1linper,q2linper,rlinper]=ilinp();
case 6 then [lic_a,lic_b]=ilic();
case 7 then [p_ppr,p_ppa,p_ppm,p_ppb,p_ppk]=ip_p();
end
resume(k=k,debit=debit,x2in=x2in,ppr=ppr,ppa=ppa,pps=pps,ppb=ppb,ppk=ppk,...
       ppl=ppl,qeps=qeps,q1linper=q1linper,q2linper=q2linper,...
       rlinper=rlinper,ppm=ppm,alin=alin,p_ppr=p_ppr,p_ppa=p_ppa,...
       p_ppm=p_ppm,p_ppb=p_ppb,p_ppk=p_ppk,lic_a=lic_a,lic_b=lic_b);
endfunction

function [k,debit,x2in]=ibio()
// bioreactor initialization

// Copyright Inria, Enpc

tit=["  bioreactor model initialisation";
   "x(1): biomass concentration ";
   "x(2): sugar concentration"; 
   " ";
   "xdot(1)=mu_td(x(2))*x(1)- debit*x(1)";
   "xdot(2)=-k*mu_td(x(2))*x(1)-debit*x(2)+debit*x2in";
   "mu(x):= x/(1+x)"];
k=k;debit=debit;x2in=x2in;
x=x_mdialog(tit,['k';'debit';'x2in'],[string(k);string(debit);string(x2in)]);
if ~isempty(x) then k=evstr(x(1));debit=evstr(x(2));x2in=evstr(x(3));end
endfunction

function [ppr,ppa,pps,ppb,ppk,ppl]=icompet()

// Copyright Inria, Enpc

tit=["  competition model initialisation";
     "xdot(1) = ppr*x(1)*(1-x(1)/ppk) - u*ppa*x(1)*x(2)";
     "xdot(2) = pps*x(2)*(1-x(2)/ppl) - u*ppb*x(1)*x(2)"];
ppr=ppr;ppa=ppa;pps=pps;ppb=ppb;ppk=ppk;ppl=ppl;
x=x_mdialog(tit,['ppr';'ppa';'pps';'ppb';'ppk';'ppl'],...
	string([ppr;ppa;pps;ppb;ppk;ppl]));
if ~isempty(x) then
  ppr=evstr(x(1));
  ppa=evstr(x(2));
  pps=evstr(x(3));
  ppb=evstr(x(4));
  ppk=evstr(x(5));
  ppl=evstr(x(6));
end
endfunction

function [qeps]=icycl()

// Copyright Inria, Enpc

//[qeps]=icycl()
tit=["  system with limit cycle ";
     " xdot=a*x+qeps(1-||x||**2)x";" Enter qeps"];
qeps=qeps;
rep=x_mdialog(tit,m2s([]),m2s([]),string(qeps));
if ~isempty(rep) then qeps=evstr(rep);end
endfunction

function [alin]=ilinear()

// Copyright Inria, Enpc

alin=alin;
rep=x_mdialog(['xdot=a*x';'2x2 matrix of the linear system'],...
	m2s([]),m2s([]),string(alin));
if ~isempty(rep) then alin=evstr(rep);end
endfunction

function [alin,qeps,q1linper,q2linper,rlinper]=ilinp()

// Copyright Inria, Enpc

tit=[" quadratic model ";
     "xdot= a*x+(1/2)*qeps*[(x'')*q1*x;(x'')*q2*x]+r"];
alin=alin;
qeps=qeps;
rlinper=rlinper;
q1linper=q1linper;
q2linper=q2linper;
x=x_mdialog(tit,['qeps';'r'],[string(qeps);string(rlinper)]);
if ~isempty(x) then
  qeps=evstr(x(1));
  rlinper=evstr(x(2));
end
rep=x_mdialog([tit;'Enter a'],m2s([]),m2s([]),string(alin));
if ~isempty(rep) then alin=evstr(rep);end
rep=x_mdialog([tit;'Enter q1linper'],m2s([]),m2s([]),string(q1linper));
if ~isempty(rep) then q1linper=evstr(rep);end
rep=x_mdialog([tit;'Enter q2linper'],m2s([]),m2s([]),string(q2linper));
if ~isempty(rep) then q2linper=evstr(rep);end
endfunction

function [lic_a,lic_b]=ilic()

// Copyright Inria, Enpc

tit=[" linear system with a feedback ";
	"xdot= a*x +b*(-k*x);"];
lic_a=lic_a;
lic_b=lic_b;
rep=x_mdialog([tit;"Enter a"],m2s([]),m2s([]),string(lic_a));
if ~isempty(rep) then lic_a=evstr(rep);end
rep=x_mdialog([tit;"Enter b"],m2s([]),m2s([]),string(lic_b));
if ~isempty(rep) then lic_b=evstr(rep);end
endfunction

function [p_ppr,p_ppa,p_ppm,p_ppb,p_ppk]=ip_p()

// Copyright Inria, Enpc

tit=["  prey predator model initialisation";
     "xdot(1) = p_ppr*x(1)*(1-x(1)/p_ppk) - p_ppa*x(1)*x(2) - u*x(1);";
     "xdot(2) = -p_ppm*x(2)             + p_ppb*x(1)*x(2) - u*x(2);"];
p_ppr=p_ppr;
p_ppa=p_ppa;
p_ppm=p_ppm;
p_ppb=p_ppb;
p_ppk=p_ppk;
x=x_mdialog(tit,['p_ppr';'p_ppa';'p_ppm';'p_ppb';'p_ppk'],...
	string([p_ppr;p_ppa;p_ppm;p_ppb;p_ppk]));
if ~isempty(x) then
  p_ppr=evstr(x(1));
  p_ppa=evstr(x(2));
  p_ppm=evstr(x(3));
  p_ppb=evstr(x(4));
  p_ppk=evstr(x(5));
end
endfunction
