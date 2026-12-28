function e2_figures(out,x,sliceValueRef,sliceValue,uRef,uHat,policyCoordinateRMS)
 
blue = '#155C80';
red = '#C4542F';
teal = '#098375';
ii = 1:24:numel(x);  
f = figure('Color','w','Visible','off','Position',[60 60 1100 364]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');

nexttile;
plot(x,sliceValueRef,'-','Color',blue,'LineWidth',2.4);
hold on;
plot(x(ii),sliceValue(ii),'o','Color',red,'MarkerFaceColor','w',...
    'MarkerSize',5.5,'LineWidth',1.7);
axis padded;
ytickformat('%.4f');
title('(a) Value');
xlabel('First coordinate');
ylabel('V(0,x)');
periodicAxis();
legend('Reference','Particle','Location','southoutside','Orientation','horizontal');

nexttile;
plot(x,uRef,'-','Color',blue,'LineWidth',2.4);
hold on;
plot(x(ii),uHat(ii),'o','Color',red,'MarkerFaceColor','w',...
    'MarkerSize',5.5,'LineWidth',1.7);
axis padded;
title('(b) First control');
xlabel('First coordinate');
ylabel('Angle (rad)');
periodicAxis();
legend('Reference','Particle','Location','southoutside','Orientation','horizontal');

nexttile;
angleError = policyCoordinateRMS*1e3;
coordinate = 1:numel(angleError);
area(coordinate,angleError,'FaceColor',[.86 .94 .93],'LineStyle','none');
hold on;
p = plot(coordinate,angleError,'Color',teal,'LineWidth',2.3);
title('(c) Angular error');
xlabel('Control coordinate');
ylabel('RMS (10^{-3} rad)');
xlim([1 1000]);
xticks([1 250 500 750 1000]);
ylim([0 max(angleError)*1.1]);
legend(p,'4096 full states','Location','southoutside','Orientation','horizontal');
e2_finish(f,out,'solution_errors');
end

function periodicAxis()
xlim([-3.3 3.3]);
xticks([-pi,-pi/2,0,pi/2,pi]);
xticklabels(["-\pi","-\pi/2","0","\pi/2","\pi"]);
end
