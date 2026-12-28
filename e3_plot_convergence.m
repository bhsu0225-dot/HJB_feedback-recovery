function e3_plot_convergence(dt,valueError,integrated,policyError,awayError,out)
 
fig = figure('Visible','off','Color','w','Position',[100,100,980,410]);
tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');

nexttile;
loglog(dt,valueError,'-o','LineWidth',1.4);
grid on;
xlabel('Time step');
ylabel('Value RMS error');
title('(a) Fixed Fourier space');

nexttile;
loglog(dt,integrated,'-o','LineWidth',1.4);
hold on;
loglog(dt,policyError,'--x','LineWidth',1.4);
loglog(dt,awayError,'-s','LineWidth',1.4);
grid on;
xlabel('Time step');
ylabel('Policy RMS error');
title('(b) Effect of switching');
legend('Integrated','Sampled','Sampled away','Location','southoutside','Orientation','horizontal');
set(findall(fig,'Type','axes'),'FontName','Times New Roman','FontSize',11);
exportgraphics(fig,fullfile(out,'time_convergence.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(out,'time_convergence.png'),'Resolution',180);
close(fig);
end
