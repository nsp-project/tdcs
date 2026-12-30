// Portrait de phase du système à cycle limite (cycllim)
//   xdot = [0,-1;1,0]*x + qeps*(1-||x||^2)*x
// À lancer dans nsp par : exec("demo.sce")

exec("loader.sce");

qeps = 0.1;

xdim = [-2,-2,2,2];   // cadre [xmin,ymin,xmax,ymax]
npts = [600,0.1];     // nombre de points et pas de temps
// points initiaux, un par colonne : dedans et dehors du cycle
pinit = [0.1, -0.1,  1.8, -1.8;
         0  ,  0  ,  1.8, -1.8];

xbasc();
// tracé seul ; sans edit=%f, fenêtre interactive avec sa barre de boutons
portrait(cycllim,xdim=xdim,npts=npts,pinit=pinit,edit=%f);
xtitle("System with limit cycle, qeps="+string(qeps));
