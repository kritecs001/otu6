// Лабораторная № 6, вариант 5. Запуск всех готовых опытов.
// Файл должен лежать рядом с семью файлами .xcos.
loadXcosLibs(); loadScicos();
folder = get_absolute_file_path("run_lab6.sce");
files = ["01_plant.xcos"; "02_reference.xcos"; "03_observer_zero.xcos";
         "04_observer_minus2.xcos"; "05_observer_minus1.xcos";
         "06_closed_zero.xcos"; "07_closed_minus2.xcos"];
names = ["4.1 Объект"; "4.2 Эталон"; "4.4 Наблюдатель (0, 0)";
         "4.4 Наблюдатель (-2, 0)"; "4.4 Наблюдатель (-1, -1)";
         "4.6 Замкнутая система (0, 0)"; "4.7 Замкнутая система (-2, 0)"];

function time = settling(t,y,yinf,a)
    r = abs(y-yinf)-a;
    idx = find(r>0);
    time = 0;
    if size(idx,"*") == 0 then return; end
    n = idx($);
    if n == size(t,"*") then error("Увеличьте время моделирования."); end
    time = t(n)+(t(n+1)-t(n))*r(n)/(r(n)-r(n+1));
endfunction

for i=1:size(files,"*")
    diagram = xcosDiagramToScilab(folder+files(i));
    clear lab6_y lab6_ym lab6_delta;
    scicos_simulate(diagram,list(),struct(),"nw");
    t=lab6_y.time; a=lab6_y.values;
    if i>2 then
        a=[a lab6_ym.values lab6_delta.values];
    end
    y=a(:,1);
    yinf=1;
    if i == 1 | (i>=3 & i<=5) then yinf=1.5; end
    if i<=2 | i>=6 then
        mprintf("%s: t5=%.2f с, t2=%.2f с, sigma=%.2f %%\n", names(i), ..
             settling(t,y,yinf,0.05*yinf),settling(t,y,yinf,0.02*yinf), ..
             max(0,max(y)-yinf)*100/yinf);
    end
    if i==4 | i==5 | i==7 then
        e=a(:,3);
        mprintf("%s: t5(Delta)=%.2f с, t2(Delta)=%.2f с\n",names(i), ..
             settling(t,e,0,0.05*abs(e(1))),settling(t,e,0,0.02*abs(e(1))));
    end
    if getscilabmode()<>"NWNI" then
        f=scf(); f.figure_name=names(i);
        if i>2 then
            subplot(2,1,1);
            plot(t,y,"b-",t,a(:,2),"r--"); legend(["y";"y_m"]);
        else
            plot(t,y,"b-");
        end
        xtitle(names(i),"t, с","Выход"); xgrid();
        if i>2 then
            subplot(2,1,2);
            plot(t,a(:,3),"g-"); xtitle("Ошибка наблюдения","t, с","Δ"); xgrid();
        end
    end
end


