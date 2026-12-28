function e2_plot_cost(out,steps,gapReference,pairedGains)
 
blue = '#155C80';
colors = ["#C4542F","#098375"];
y = gapReference*1e3;
gains = pairedGains*1e3;
assert(isequal(size(gains),[96 2]) && all(mean(gains,1)>0));

f = figure('Color','w','Visible','off','Position',[60 60 1040 350]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile;
plot(steps,y,'-o','Color',blue,'LineWidth',2.4,'MarkerSize',8,...
    'MarkerEdgeColor',blue,'MarkerFaceColor','w');
set(gca,'XMinorTick','off','XMinorGrid','off');
xticks(steps);
xticklabels(string(steps));
xlim([170 830]);
xtickangle(0);
ylim([min(0,min(y)*1.1) max(y)*1.12]);
title('(a) Cost relative to the reference value');
ylabel('Cost difference (10^{-3})');
xlabel('Number of decisions, n');
legend('Mean over 96 pairs','Location','southoutside','Orientation','horizontal');

 
nexttile;
hold on;
left = min(gains(:)) - .05*max(gains(:));
right = 1.05*max(gains(:));
n = size(gains,1);
prob = (1:n)'/n;
for j = 1:2
    g = sort(gains(:,j));
    stairs([left;g;right],[0;prob;1],'Color',char(colors(j)),'LineWidth',2.2);
end
title('(b) Empirical distribution of cost differences');
xlabel('Paired difference (10^{-3})');
ylabel('Cumulative fraction');
xlim([left right]);
ylim([-.03 1.045]);
yticks(0:.25:1);
legend('n = 200 vs. 400','n = 400 vs. 800',...
    'Location','southoutside','Orientation','horizontal');
e2_finish(f,out,'closed_loop');
end
