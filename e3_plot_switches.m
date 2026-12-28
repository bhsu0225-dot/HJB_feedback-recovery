function e3_plot_switches(C,reference,steps,integrated,policyError,out,N,Nref)
 
[kappa,w,tilt] = e3_model();
j = 0;
gap = 0;
for k = 1:numel(tilt)
    r = crossings(reference(:,k),tilt(k));
    t = crossings(C(:,k),tilt(k));
    assert(numel(t)==numel(r));
    [g,i] = max(abs(r-t));
    if ~isempty(g) && g>gap
        gap = g;
        j = k;
        refRoot = r(i);
        coarseRoot = t(i);
    end
end
assert(gap>0);
center = (coarseRoot+refRoot)/2;
writetable(table(N,Nref,j,refRoot,coarseRoot,center,gap),fullfile(out,'switch_detail.csv'));
[fig,blue,orange,teal] = e3_figure(345);
tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');

nexttile;
hold on;
patch(.5*[-1 1 1 -1],[-1.35 -1.35 1.35 1.35],[.89 .95 .94], ...
    'EdgeColor','none','HandleVisibility','off');
drawPolicy(reference(:,j),tilt(j),kappa,w,refRoot,center,gap,blue,'-');
drawPolicy(C(:,j),tilt(j),kappa,w,coarseRoot,center,gap,orange,'--');
p = floor(log10(gap));
text(0,0,sprintf('%.2f \\times 10^{%d}',gap/10^p,p), ...
    'HorizontalAlignment','center','Color',teal,'FontSize',15);
xlim([-1.25 1.25]);
ylim([-1.35 1.35]);
xticks(-1:.5:1);
yticks(-1:1);
grid on;
xlabel('(x - x_{mid}) / |\Delta x|');
ylabel('Control');
title(sprintf('(a) Switch displacement in class %d',j));
legend(sprintf('N = %d',Nref),sprintf('N = %d',N));

nexttile;
loglog(steps,integrated,'-o','Color',blue, ...
    'MarkerFaceColor','w','LineWidth',2,'MarkerSize',8);
hold on;
loglog(steps,policyError,'--s','Color',orange, ...
    'MarkerFaceColor','w','LineWidth',2,'MarkerSize',7);
xlim([.8*min(steps) 1.25*max(steps)]);
xticks(steps);
xticklabels(string(steps));
errs = [integrated;policyError];
pLo = floor(log10(min(errs)/1.3));
pHi = ceil(log10(1.3*max(errs)));
ylim(10.^[pLo pHi]);
yticks(10.^(pLo:ceil((pHi-pLo)/6):pHi));
grid on;
set(gca,'XMinorTick','off','YMinorTick','off','XMinorGrid','off','YMinorGrid','off');
xlabel('Time steps, N');
ylabel('Policy RMS error');
title('(b) Integrated and sampled errors');
legend('Integrated','Sampled');
set(findall(fig,'Type','axes'),'Box','off','TickDir','out');
exportgraphics(fig,fullfile(out,'switches.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(out,'switches.png'),'Resolution',180);
close(fig);
fprintf('Class %d: reference root %.14f, N=%d root %.14f, midpoint %.14f.\n', ...
    j,refRoot,N,coarseRoot,center);
end

function r = crossings(c,bias)
x = linspace(-pi,pi,8193)';
f = linearTerm(c,bias,x);
k = find(f(1:end-1).*f(2:end)<0);
r = arrayfun(@(i)fzero(@(y)linearTerm(c,bias,y),x(i:i+1)),k);
end

function l = linearTerm(c,bias,x)
[~,D] = e3_fourier(x,(numel(c)-1)/2);
l = D*c+bias;
end

function drawPolicy(c,bias,kappa,w,root,center,gap,color,style)
 
z = (root-center)/gap;
x = [linspace(-1.25,z,200),linspace(z,1.25,200)];
[~,D,D2] = e3_fourier(center+gap*x,(numel(c)-1)/2);
q = .5*kappa*(D2*c)-2*w;
l = D*c+bias;
[~,u] = e3_minimum(q,l,w,1.6);
u(200:201) = sign(u([199;202])).*sqrt(-q(200:201)/(2*w));
plot(x(1:200),u(1:200),style,'Color',color,'LineWidth',2.2);
plot(x(201:end),u(201:end),style,'Color',color,'LineWidth',2.2,'HandleVisibility','off');
end
