// Лабораторная № 6, вариант 5. Генератор схем Xcos.
// Выполнить один раз командой exec("build_xcos.sce", -1).
// Все блоки входят в стандартную поставку Scilab/Xcos.
loadXcosLibs();
loadScicos();
outdir = get_absolute_file_path("build_xcos.sce");

function [d, n] = block(d, b, x, y, w, h, label)
    b.graphics.orig = [x, y];
    b.graphics.sz = [w, h];
    if label <> "" then
        shape = "shape=rectangle;perimeter=rectanglePerimeter;";
        if b.gui == "SUMMATION" then
            shape = "shape=ellipse;perimeter=ellipsePerimeter;";
        elseif b.gui == "GAINBLK_f" then
            shape = "shape=triangle;perimeter=trianglePerimeter;direction=east;";
        end
        font = "18"; if b.gui == "GAINBLK_f" then font = "15"; end
        b.graphics.style = "blockWithLabel;"+shape+"rounded=0;fillColor=#FFFFFF;gradientColor=none;strokeColor=#202020;strokeWidth=0.85;fontSize="+font+";spacing=0;verticalLabelPosition=middle;verticalAlign=middle;" + b.graphics.style + "displayedLabel=" + label;
    end
    n = length(d.objs) + 1;
    d.objs(n) = b;
endfunction

function d = wire(d, a, ap, b, bp, bends, event)
    from = d.objs(a);
    dest = d.objs(b);
    l = scicos_link();
    l.from = [a, ap, 0];
    l.to = [b, bp, 1];
    n = length(d.objs) + 1;
    if event then
        from.graphics.peout(ap) = n;
        dest.graphics.pein(bp) = n;
        l.ct = [5, -1];
        x0 = from.graphics.orig(1) + from.graphics.sz(1)/2;
        y0 = from.graphics.orig(2);
        x1 = dest.graphics.orig(1) + dest.graphics.sz(1)/2;
        y1 = dest.graphics.orig(2) + dest.graphics.sz(2);
    else
        from.graphics.pout(ap) = n;
        dest.graphics.pin(bp) = n;
        l.ct = [1, 1];
        x0 = from.graphics.orig(1) + from.graphics.sz(1);
        y0 = from.graphics.orig(2) + from.graphics.sz(2)*(1-ap/(size(from.graphics.pout,"*")+1));
        x1 = dest.graphics.orig(1);
        y1 = dest.graphics.orig(2) + dest.graphics.sz(2)*(1-bp/(size(dest.graphics.pin,"*")+1));
    end
    if isempty(bends) then
        l.xx = [x0; x1];
        l.yy = [y0; y1];
    else
        l.xx = [x0; bends(:,1); x1];
        l.yy = [y0; bends(:,2); y1];
    end
    d.objs(a) = from;
    d.objs(b) = dest;
    d.objs(n) = l;
endfunction

function b = transfer(num, den, numExpr, denExpr)
    b = CLR("define");
    H = cont_frm(num,den);
    [A,B,C,D] = H(2:5);
    b.model.rpar = [A(:);B(:);C(:);D(:)];
    b.model.state = zeros(size(A,1),1);
    b.model.dep_ut = [norm(D,1)<>0, %t];
    b.graphics.exprs = [numExpr;denExpr];
endfunction

function b = plusminus(signs, mirrored)
    b = SUMMATION("define");
    n = size(signs,"*");
    b.model.in = -ones(n,1);
    b.model.in2 = -2*ones(n,1);
    b.model.ipar = matrix(signs,-1,1);
    b.graphics.pin = zeros(n,1);
    b.graphics.in_implicit = repmat("E",n,1);
    b.graphics.in_style = repmat("",n,1);
    b.graphics.in_label = repmat("",n,1);
    b.graphics.exprs = sci2exp(b.model.ipar);
    b.graphics.style = "";
    if argn(2)==2 then
        if mirrored then b.graphics.style = "mirror=true;"; end
    end
endfunction

function b = gain(g, mirrored)
    b = GAINBLK_f("define");
    b.model.rpar = g;
    b.graphics.exprs = string(g);
    if argn(2)==2 then
        if mirrored then b.graphics.style = "mirror=true;"; end
    end
endfunction

function b = integrator_block(x0)
    b = INTEGRAL_m("define");
    b.model.state = x0;
    b.graphics.exprs(1) = msprintf("%.17g",x0);
endfunction

function b = step_one()
    b = STEP_FUNCTION("define");
    inner = b.model.rpar;
    s = inner.objs(1);
    s.model.firing = 0;
    s.model.rpar = [1;1];
    s.graphics.exprs = ["0";"0";"1"];
    inner.objs(1) = s;
    b.model.rpar = inner;
endfunction

function d = sinks(d, source, port, x, y, tf, ymin, ymax, scopeName,name,win)
    b = CSCOPE("define");
    b.model.rpar = [0;ymin;ymax;tf];
    b.model.ipar(1) = win;
    b.graphics.exprs(2) = string(win);
    b.model.ipar(3) = 40;
    wpos = [20+(win-20020)*335;100];
    wdim = [410;360];
    b.model.ipar(12:15) = [wpos;wdim];
    nameBytes = ascii(scopeName);
    b.model.ipar = [b.model.ipar(1:15);nameBytes(:);size(nameBytes,"*")];
    b.graphics.exprs(3:4) = [sci2exp(wpos);sci2exp(wdim)];
    b.graphics.exprs(5:8) = string([ymin;ymax;tf;40]);
    b.graphics.exprs(10) = scopeName;
    b.graphics.id = scopeName;
    [d,scope] = block(d,b,x+143,y+26,124,40,"Осциллограф");

    b = TOWS_c("define");

    b.model.ipar = [20000;length(name);ascii(name)'];
    b.graphics.exprs = ["20000";name;"0"];
    [d,logger] = block(d,b,x+143,y+107,124,36,"В Scilab");
    [d,spl] = block(d,SPLIT_f("define"),x+65,y,6,6,"");
    d = wire(d,source,port,spl,1,[],%f);
    d = wire(d,spl,1,scope,1,[x+107,y+3;x+107,y+46],%f);
    d = wire(d,spl,2,logger,1,[x+108,y+3;x+108,y+125],%f);

    b = SampleCLK("define");
    b.model.rpar = [0.002,0];
    b.graphics.exprs = ["0.002";"0"];
    [d,clk] = block(d,b,x+156,y-95,98,40,"Шаг 0,002 с");
    [d,ev] = block(d,CLKSPLIT_f("define"),x+202,y-25,6,6,"");
    d = wire(d,clk,1,ev,1,[],%t);
    d = wire(d,ev,1,scope,1,[],%t);
    d = wire(d,ev,2,logger,1,[x+286,y-22;x+286,y+89;x+205,y+89],%t);
endfunction

function d = base(tf,title)
    d = scicos_diagram();
    d.props.title = title;
    d.props.tf = tf;
    d.props.tol(1:2) = [1e-10;1e-9];
    d.props.tol(7) = 0.02;
endfunction

function b = scope_sink(name, varname, tf, ymin, ymax, win)
    inner = scicos_diagram();
    inner.props.title = name;
    [inner, in] = block(inner, IN_f("define"), 35, 185, 35, 30, "");
    inner = sinks(inner,in,1,70,200,tf,ymin,ymax,name,varname,win);
    model = scicos_model();
    model.sim = "super";
    model.in = 1;
    model.in2 = 1;
    model.intyp = 1;
    model.rpar = inner;
    model.blocktype = "h";
    b = standard_define([70 48], model, [], []);
    b.gui = "SUPER_f";
    b.graphics.id = name;
endfunction

function d = simple(isref)
    s = %s;
    if isref then
        d = base(12,"4.2 Эталон");
        sys = transfer(12,(s+2)^2*(s+3),"12","(s+2)^2*(s+3)");
        label = "$\frac{12}{(p+2)^2(p+3)}$";
        name = "Эталон";
        ymax = 1.15;
    else
        d = base(32,"4.1 Объект");
        sys = transfer(1.5,4*s^2+1.6*s+1,"1.5","4*s^2+1.6*s+1");
        label = "$\frac{k_0}{T^2p^2+2dTp+1}=\frac{1{,}5}{4p^2+1{,}6p+1}$";
        name = "Объект";
        ymax = 2.1;
    end
    [d, step] = block(d, step_one(), 30, 60, 53, 48, "");
    [d, sys] = block(d, sys, 181, 54, 280, 60, label);
    [d, graph] = block(d, scope_sink(name,"lab6_y",d.props.tf,-0.1,ymax,20020), 566, 60, 65, 48, "$\boxed{y}$");
    d = wire(d, step, 1, sys, 1, [], %f);
    d = wire(d, sys, 1, graph, 1, [], %f);
endfunction

function d = observer_diagram(closed,ym0,vm0,title)
    s = %s;
    T = 2; k0 = 1.5;
    tf = 32;
    if closed then tf = 12; end
    d = base(tf,title);
    [d, step] = block(d, step_one(), 21, 48, 45, 40, "");
    if closed then
        [d, errV] = block(d, plusminus([1;-1]), 111, 48, 38, 40, "$ $");
        [d, ks] = block(d, transfer(32,s,"32","s"), 192, 44, 91, 48, "$\frac{32}{p}$");
        [d, reg] = block(d, plusminus([1;-1]), 332, 48, 38, 40, "$ $");
        d = wire(d, step, 1, errV, 1, [91,68;91,61], %f);
        d = wire(d, errV, 1, ks, 1, [], %f);
        d = wire(d, ks, 1, reg, 1, [308,68;308,61], %f);
        source = reg;
    else
        b = d.objs(step); b.graphics.orig(1) = 258; d.objs(step) = b;
        source = step;
    end
    [d, su] = block(d, SPLIT_f("define"), 403, 66, 4, 4, "");
    [d, plant] = block(d, transfer(k0,4*s^2+1.6*s+1,"1.5","4*s^2+1.6*s+1"), 495, 40, 295, 56, "$\frac{k_0}{T^2p^2+2dTp+1}=\frac{1{,}5}{4p^2+1{,}6p+1}$");
    [d, sy] = block(d, SPLIT_f("define"), 879, 66, 4, 4, "");
    d = wire(d, source, 1, su, 1, [], %f);
    d = wire(d, su, 1, plant, 1, [], %f);
    d = wire(d, plant, 1, sy, 1, [], %f);

    tau = 5/58;
    b0 = (256*tau-1)/1.5;
    b1 = (192*tau-1.6-tau)/1.5;
    [d, plusU] = block(d, plusminus([1;1]), 374, 151, 38, 40, "$+$");
    correction = transfer(b1*s+b0,tau*s+1,"(192*(5/58)-1.6-5/58)/1.5*s+(256*(5/58)-1)/1.5","(5/58)*s+1");
    correction.graphics.style = "mirror=true;";
    [d, filterL] = block(d, correction, 462, 143, 283, 56, "$\frac{9{,}910345p+14{,}045977}{0{,}086207p+1}$");
    [d, delta] = block(d, plusminus([1;-1],%t), 951, 219, 40, 42, "$ $");
    [d, sd] = block(d, SPLIT_f("define"), 891, 238, 4, 4, "");
    d = wire(d, su, 2, plusU, 1, [405,121;350,121;350,164], %f);
    d = wire(d, sy, 1, delta, 1, [1031,68;1031,233], %f);
    d = wire(d, delta, 1, sd, 1, [], %f);
    d = wire(d, sd, 1, filterL, 1, [893,171;768,171], %f);
    d = wire(d, filterL, 1, plusU, 2, [436,171;436,211;346,211;346,178], %f);

    // Состояния интеграторов, как в образце: x=y_m/k0 и x'=y_m'/k0.
    [d, gu] = block(d, gain(1/T^2), 375, 301, 100, 46, "$1/T^2$");
    [d, acc] = block(d, plusminus([1;-1;-1]), 541, 297, 44, 54, "$ $");
    [d, iv] = block(d, integrator_block(vm0/k0), 620, 301, 49, 46, "$\frac{1}{p}$");
    [d, sv] = block(d, SPLIT_f("define"), 698, 322, 4, 4, "");
    [d, iy] = block(d, integrator_block(ym0/k0), 739, 301, 49, 46, "$\frac{1}{p}$");
    [d, sx] = block(d, SPLIT_f("define"), 819, 322, 4, 4, "");
    [d, gm] = block(d, gain(k0), 868, 302, 85, 44, "$k_0$");
    [d, sm] = block(d, SPLIT_f("define"), 985, 322, 4, 4, "");
    [d, gx] = block(d, gain(1/T^2,%t), 646, 242, 105, 42, "$1/T^2$");
    [d, gv] = block(d, gain(0.4,%t), 642, 375, 105, 45, "$2d/T$");
    d = wire(d, plusU, 1, gu, 1, [427,171;427,274;350,274;350,324], %f);
    d = wire(d, gu, 1, acc, 1, [517,324;517,310], %f);
    d = wire(d, acc, 1, iv, 1, [], %f);
    d = wire(d, iv, 1, sv, 1, [], %f);
    d = wire(d, sv, 1, iy, 1, [], %f);
    d = wire(d, iy, 1, sx, 1, [], %f);
    d = wire(d, sx, 1, gm, 1, [], %f);
    d = wire(d, gm, 1, sm, 1, [], %f);
    d = wire(d, sm, 1, delta, 2, [1007,324;1007,247], %f);
    d = wire(d, sx, 2, gx, 1, [821,263;771,263], %f);
    d = wire(d, gx, 1, acc, 2, [528,263;528,324], %f);
    d = wire(d, sv, 2, gv, 1, [701,365;775,365;775,398], %f);
    d = wire(d, gv, 1, acc, 3, [513,398;513,337], %f);

    if closed then
        [d, rv] = block(d, gain(26.4,%t), 637, 450, 94, 40, "$26{,}4$");
        [d, ry] = block(d, gain(63,%t), 637, 516, 94, 40, "$63$");
        [d, fb] = block(d, plusminus([1;1],%t), 531, 471, 42, 44, "$+$");
        d = wire(d, sy, 2, errV, 2, [881,112;91,112;91,75], %f);
        d = wire(d, sv, 3, rv, 1, [701,348;796,348;796,435;755,435;755,470], %f);
        d = wire(d, sx, 3, ry, 1, [821,536;755,536], %f);
        d = wire(d, rv, 1, fb, 1, [595,470;595,486], %f);
        d = wire(d, ry, 1, fb, 2, [595,536;595,500], %f);
        d = wire(d, fb, 1, reg, 2, [312,493;312,75], %f);
    end

    ymax = 2.15;
    if closed then ymax = 1.35; end
    ymin = -2.2;
    if ym0 == 0 then ymin = -0.15; end
    errlim = 2.15;
    if ym0 == 0 then errlim = 0.1; end
    [d, plotY] = block(d, scope_sink("Выход объекта y","lab6_y",tf,ymin,ymax,20020), 1140, 130, 61, 43, "$\boxed{y}$");
    [d, plotD] = block(d, scope_sink("Ошибка наблюдения Delta","lab6_delta",tf,-errlim,errlim,20022), 1140, 253, 61, 43, "$\boxed{\Delta}$");
    [d, plotM] = block(d, scope_sink("Выход наблюдателя ym","lab6_ym",tf,ymin,ymax,20021), 1140, 327, 61, 43, "$\boxed{y_m}$");
    plantPort = 2;
    if closed then plantPort = 3; end
    d = wire(d, sy, plantPort, plotY, 1, [1068,68;1068,151], %f);
    d = wire(d, sd, 2, plotD, 1, [893,279;1116,279;1116,275], %f);
    d = wire(d, sm, 2, plotM, 1, [1068,324;1068,349], %f);
endfunction

files = ["01_plant.xcos";"02_reference.xcos";"03_observer_zero.xcos";"04_observer_minus2.xcos";"05_observer_minus1.xcos";"06_closed_zero.xcos";"07_closed_minus2.xcos"];
models = list(simple(%f), simple(%t), ..
    observer_diagram(%f,0,0,"4.4 Наблюдатель (0,0)"), ..
    observer_diagram(%f,-2,0,"4.4 Наблюдатель (-2,0)"), ..
    observer_diagram(%f,-1,-1,"4.4 Наблюдатель (-1,-1)"), ..
    observer_diagram(%t,0,0,"4.6 Замкнутая система (0,0)"), ..
    observer_diagram(%t,-2,0,"4.7 Замкнутая система (-2,0)"));
for i = 1:size(files,"*")
    filename = outdir + files(i);
    xcosDiagramToScilab(filename, models(i));
    lines = mgetl(filename);
    links = grep(lines, "<ExplicitLink ");
    if links <> [] then
        lines(links) = strsubst(lines(links), "style=""""", "style=""strokeColor=#222222;strokeWidth=1;endArrow=none""");
        mputl(lines, filename);
    end
    mprintf("Xcos: %s\n",files(i));
end







