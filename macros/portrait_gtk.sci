function []=portrait_gtk(fch,odem='default',xdim=[-1,-1,1,1],npts=[100,0.1],farrow='f',...
                         pinit=[],iso=%t,ngrid=[10,10],field=%t,colored=%f,edit=%t)
// phase portrait in a graphic window with a toolbar
// portrait_gtk(fch,odem=,xdim=,npts=,farrow=,pinit=,iso=,ngrid=,field=,
//              colored=,edit=)
// without argument a demo is run (system with a limit cycle)
// else only fch is required, all the other arguments are named:
//   odem  : 'default', 'discrete' or an ode solver name
//   xdim  : frame [xmin,ymin,xmax,ymax]
//   npts  : [number of points, time step]
//   farrow: 't' to draw arrows on the trajectories
//   pinit : initial points, one per column
// ngrid: size of the vector field grid, field=%f : no vector field
// iso=%f : do not use the same scale on both axes
// colored=%t : the arrows of the vector field are colored (fchamp, champ1)
// edit=%t : interactive window with a toolbar. A click in the drawing
//   starts a trajectory at the clicked point. The function returns when the
//   window is closed.
// edit=%f : the portrait is drawn in the current window, as portrait does,
//   and the function returns at once
// Copyright Inria, Enpc

  if nargin <= 0 then
    // demo mode: the code is printed and executed
    s_mat=['function xdot=demo_cycllim(t,x)';
           '  qeps=0.1;';
           '  xdot=[0,-1;1,0]*x + qeps*(1-x''*x)*x;';
           'endfunction';
           'portrait_gtk(demo_cycllim,xdim=[-2,-2,2,2],npts=[600,0.1],...';
           '             pinit=[0.1,-0.1,1.8,-1.8; 0,0,1.8,-1.8]);'];
    printf('%s\n',catenate(s_mat,sep='\n'));
    execstr(s_mat);
    return;
  end

  // the state of the window is kept in the data of its widget: nested
  // functions can not modify the variables of their parent
  function st=pg_state(win)
    st=nsp_graphic_widget(win).get_data['portrait'];
  endfunction

  function pg_save(win,st)
    nsp_graphic_widget(win).set_data[portrait=st];
  endfunction

  // integrates n steps from x0 at time t0
  function [t,y,ok]=pg_solve(st,t0,x0)
    f=st.fch;
    n=st.npts(1);
    t=t0+st.npts(2)*(0:n);
    y=x0;ok=%t;
    if st.odem == 'discrete' then
      ok=execstr('for j=1:n do y(:,j+1)=f(t(j),y(:,j));end',errcatch=%t);
    elseif st.odem == 'default' then
      ok=execstr('y=ode(x0,t0,t,f)',errcatch=%t);
    else
      ok=execstr('y=ode(x0,t0,t,f,type=st.odem)',errcatch=%t);
    end
    if ~ok then
      printf('%s\n',catenate(lasterror(),sep='\n'));
      t=t0;y=x0;
      return;
    end
    // the solver may stop before the last time
    t=t(1:size(y,'c'));
  endfunction

  // index of the first point of y outside the frame, 0 if there is none
  function k=pg_exit(y,xdim)
    out=y(1,:) < xdim(1) | y(1,:) > xdim(3) | y(2,:) < xdim(2) | ...
        y(2,:) > xdim(4) | isnan(y(1,:)) | isnan(y(2,:));
    i=find(out);
    if isempty(i) then k=0;else k=i(1);end
  endfunction

  // draws a trajectory, cut when it leaves the frame
  function pg_draw(st,y)
    k=pg_exit(y,st.xdim);
    if k <> 0 then y=y(:,1:k);end
    if isnan(y(1,$)) || isnan(y(2,$)) then y=y(:,1:$-1);end
    if isempty(y) then return;end
    // foreground color: black whatever the colormap
    style=xget('foreground');
    if st.odem == 'discrete' then style=-1;end
    if st.farrow == 't' then
      plot2d4(y(1,:)',y(2,:)',style=style,rect=st.xdim);
    else
      plot2d(y(1,:)',y(2,:)',style=style,rect=st.xdim);
    end
  endfunction

  // vector field (or empty frame) and trajectories
  function pg_plot(st)
    xdim=st.xdim;
    if st.field then
      nx=linspace(xdim(1),xdim(3),st.ngrid(1));
      ny=linspace(xdim(2),xdim(4),st.ngrid(2));
      if st.colored then
        // champ1 gives the arrows colors which depend on the norm
        xset('colormap',jetcolormap(64));
        // no variable named champ1: it would hide the function
        fchamp(st.fch,0,nx,ny,champ1=%t,rect=xdim,iso=st.iso);
      else
        fchamp(st.fch,0,nx,ny,rect=xdim,iso=st.iso);
      end
    else
      // strf="051" is isometric whatever the value of iso
      strf="011";
      if st.iso then strf="051";end
      plot2d(0,0,style=0,strf=strf,rect=xdim,iso=st.iso);
    end
    for i=1:length(st.trajs)
      pg_draw(st,st.trajs(i).y);
    end
  endfunction

  function pg_redraw(win,st)
    xset('window',win);
    xbasc(win);
    pg_plot(st);
  endfunction

  // new trajectory from x0 (column vector)
  function st=pg_new(st,x0)
    if pg_exit(x0,st.xdim) <> 0 then
      x_message('Initial value out of boundaries');
      return;
    end
    [t,y,ok]=pg_solve(st,0,x0);
    if ~ok then x_message('The integration failed');return;end
    st.trajs($+1)=hash_create(t=t,y=y);
    pg_draw(st,y);
  endfunction

  // the last trajectory is extended by npts(1) steps
  function st=pg_continue(st)
    n=length(st.trajs);
    if n == 0 then xinfo('No trajectory to continue');return;end
    tr=st.trajs(n);
    if pg_exit(tr.y,st.xdim) <> 0 then
      xinfo('The last trajectory has left the frame');
      return;
    end
    [t,y,ok]=pg_solve(st,tr.t($),tr.y(:,$));
    if ~ok then x_message('The integration failed');return;end
    pg_draw(st,y);
    tr.t=[tr.t,t(2:$)];
    tr.y=[tr.y,y(:,2:$)];
    st.trajs(n)=tr;
  endfunction

  // asks for numbers, v is [] if cancelled or invalid
  function v=pg_ask(title,labels,values)
    v=[];
    rep=x_mdialog(title,labels,sprintf('%g',values(:)));
    if isempty(rep) then return;end
    ok=execstr('u=evstr(rep)',errcatch=%t);
    if ~ok then lasterror();end
    if ok && size(u,'*') == size(labels,'*') then
      v=matrix(u,1,-1);
    else
      x_message('Invalid values');
    end
  endfunction

  function pg_action(win,name)
    st=pg_state(win);
    xset('window',win);
    select name
     case {'field','colored','iso'} then
      st(name)=~st(name);
      pg_redraw(win,st);
     case 'grid' then
      v=pg_ask('Number of grid points',['Nx';'Ny'],st.ngrid);
      if isempty(v) then return;end
      st.ngrid=max(round(v),2);
      pg_redraw(win,st);
     case 'frame' then
      v=pg_ask('Graphic boundaries',['xmin';'ymin';'xmax';'ymax'],st.xdim);
      if isempty(v) then return;end
      if v(3) <= v(1) || v(4) <= v(2) then
        x_message('We must have xmin < xmax and ymin < ymax');
        return;
      end
      st.xdim=v;
      pg_redraw(win,st);
     case 'step' then
      v=pg_ask('Requested points and step',['n points';'step'],st.npts);
      if isempty(v) then return;end
      if v(1) < 1 || v(2) == 0 then x_message('Invalid values');return;end
      st.npts=[round(v(1)),v(2)];
     case 'point' then
      xd=st.xdim;
      v=pg_ask('Initial point',['x';'y'],[xd(1)+xd(3),xd(2)+xd(4)]/2);
      if isempty(v) then return;end
      st=pg_new(st,v');
     case 'continue' then
      st=pg_continue(st);
     case 'clear' then
      st.trajs=list();
      pg_redraw(win,st);
    end
    pg_save(win,st);
  endfunction

  // pixel position of an event to coordinates of the drawing. xchange can
  // not be used: in an event handler it does not have the scale of the axes
  function [xf,yf]=pg_coords(win,x,y)
    xset('window',win);
    A=get_figure(win).children(1);
    wdim=xget('wdim');
    w=wdim(1)*A.wrect(3);h=wdim(2)*A.wrect(4);
    // margins: left, right, top, bottom
    m=A.arect;
    pw=w*(1-m(1)-m(2));ph=h*(1-m(3)-m(4));
    r=A.frect;
    sx=pw/(r(3)-r(1));sy=ph/(r(4)-r(2));
    // isometric scale: the frame is centered and enlarged in one direction
    if A.iso then sx=min(sx,sy);sy=sx;end
    cx=wdim(1)*A.wrect(1)+w*m(1)+pw/2;
    cy=wdim(2)*A.wrect(2)+h*m(3)+ph/2;
    xf=(r(1)+r(3))/2+(x-cx)/sx;
    yf=(r(2)+r(4))/2-(y-cy)/sy;
  endfunction

  function pg_click(win,x,y)
    st=pg_state(win);
    [xf,yf]=pg_coords(win,x,y);
    st=pg_new(st,[xf;yf]);
    pg_save(win,st);
  endfunction

  // events and buttons are ignored while one of them is processed
  function pg_run(fn,args)
    persistent(busy=%f);
    if busy then return;end
    busy=%t;
    // busy must be reset even if an error occurs
    ok=execstr('fn(args(:))',errcatch=%t);
    busy=%f;
    if ~ok then printf('%s\n',catenate(lasterror(),sep='\n'));end
  endfunction

  function portrait_gtk_event(win,x,y,ibut,imask)
    // the close event is received when the window does not exist anymore
    if ibut == -1000 then return;end
    if ibut == 0 then
      // left button
      pg_run(pg_click,list(win,x,y));
    elseif ibut == -1 then
      [xf,yf]=pg_coords(win,x,y);
      xinfo('click: new trajectory      ('+string(xf)+', '+string(yf)+')');
    end
  endfunction

  function pg_button(button,args)
    pg_run(pg_action,args);
  endfunction

  function pg_toolbar(win,st)
    // the window contains a vertical box whose first child is the box of
    // the menubar: the toolbar is added below the menubar
    menubox=nsp_graphic_widget(win).get_child[].get_children[](1);
    bar=gtk_box_new(GTK.ORIENTATION_HORIZONTAL,spacing=4);
    names=['field','colored','iso','grid','frame','step','point','continue','clear'];
    icons=['weather-windy','preferences-color','','view-grid','zoom-fit-best','preferences-system',...
           'list-add','media-skip-forward','edit-clear-all']+'-symbolic';
    tips=['Vector field on/off','Colored vector field (champ1)',...
          'Same scale on both axes (iso)','Grid size of the vector field',...
          'Frame (xmin, ymin, xmax, ymax)','Number of points and time step',...
          'New initial point','Continue the last trajectory',...
          'Erase the trajectories'];
    for i=1:size(names,'*')
      toggle=or(names(i) == ['field','colored','iso']);
      if toggle then
        button=gtk_toggle_button_new();
        button.set_active[st(names(i))];
      else
        button=gtk_button_new();
      end
      if names(i) == 'iso' then
        // no icon of the theme shows it
        button.set_label['1:1'];
      elseif gtk_get_major_version() >= 4 then
        button.set_icon_name[icons(i)];
      else
        button.set_image[gtk_image_new_from_icon_name(icons(i),GTK.ICON_SIZE_BUTTON)];
      end
      button.set_tooltip_text[tips(i)];
      button.set_focus_on_click[%f];
      sig='clicked';
      if toggle then sig='toggled';end
      button.connect[sig,pg_button,list(win,names(i))];
      if gtk_get_major_version() >= 4 then
        bar.append[button];
      else
        bar.pack_start[button,expand=%f,fill=%f,padding=0];
      end
    end
    if gtk_get_major_version() >= 4 then
      menubox.append[bar];
    else
      menubox.pack_start[bar,expand=%f,fill=%t,padding=0];
      bar.show_all[];
    end
  endfunction

  function pg_quit(w,args)
    gtk_main_quit();
  endfunction

  st=hash_create(fch=fch,odem=odem,xdim=matrix(xdim,1,-1),...
                 npts=matrix(npts,1,-1),farrow=farrow,iso=iso,...
                 ngrid=max(matrix(ngrid,1,-1),2),field=field,colored=colored,
                 trajs=list());

  if ~edit then
    xselect();
    pg_plot(st);
    for i=1:size(pinit,'c')
      if pg_exit(pinit(:,i),st.xdim) <> 0 then
        printf('Points outside the frame removed\n');
      else
        st=pg_new(st,pinit(:,i));
      end
    end
    return;
  end

  xinit(name='Phase portrait',cairo=%t,opengl=%f);
  win=xget('window');
  // zoom and 3d rotation are replaced by the frame button
  for name=['Zoom','UnZoom','3D Rot.'] do delmenu(win,name);end
  pg_redraw(win,st);
  for i=1:size(pinit,'c')
    st=pg_new(st,pinit(:,i));
  end
  pg_save(win,st);
  pg_toolbar(win,st);
  seteventhandler('portrait_gtk_event');
  nsp_graphic_widget(win).connect["unrealize",pg_quit];
  // wait until the window is closed
  gtk_main();
endfunction
