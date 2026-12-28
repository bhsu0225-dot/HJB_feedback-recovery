function example1_solution_errors()
 
out = fullfile(fileparts(mfilename('fullpath')),'outputs','solution_errors');
if ~isfolder(out)
    mkdir(out);
end

 
[d,T,B,R] = e1_data();
N = 320;
tau = linspace(0,T,N+1);
[P,p,c] = e1_advance(N);
[Pr,pr,cr] = e1_reference(tau,2e-12);

 
seed = 20261107;
rng(seed,'twister');
X = randn(4096,d);
z = linspace(-3,3,201)';
direction = sin((1:d)'*pi/d);
direction = direction/norm(direction);
Xs = z*direction';

timeValueError = zeros(N+1,1);
timePolicyError = zeros(N+1,1);
sliceValueAbs = zeros(numel(z),N+1);
slicePolicyRMS = zeros(numel(z),N+1);
for k = 1:N+1
    [V,u] = e1_evaluate(X,P(:,:,k),p(:,k),c(k),B,R);
    [Vr,ur] = e1_evaluate(X,Pr(:,:,k),pr(:,k),cr(k),B,R);
    timeValueError(k) = norm(V-Vr)/norm(Vr);
    timePolicyError(k) = norm(u-ur,'fro')/norm(ur,'fro');

    [Vs,us] = e1_evaluate(Xs,P(:,:,k),p(:,k),c(k),B,R);
    [Vrs,urs] = e1_evaluate(Xs,Pr(:,:,k),pr(:,k),cr(k),B,R);
    sliceValueAbs(:,k) = abs(Vs-Vrs);
    slicePolicyRMS(:,k) = sqrt(mean((us-urs).^2,2));
end

 
stateDimension = d;
controlDimension = d;
timeSteps = N;
valueRelativeL2 = timeValueError(end);
policyRelativeL2 = timePolicyError(end);
valueRMSE = sqrt(mean((V-Vr).^2));
policyCoordinateRMSE = sqrt(mean((u-ur).^2,'all'));
assert(all(isfinite([valueRelativeL2,policyRelativeL2,valueRMSE,policyCoordinateRMSE])));
metrics = table(stateDimension,controlDimension,T,timeSteps,valueRelativeL2, ...
    policyRelativeL2,valueRMSE,policyCoordinateRMSE);
writetable(metrics,fullfile(out,'errors.csv'));
disp(metrics);

slice = table(z,Vs,Vrs,Vs-Vrs,us(:,1),urs(:,1),slicePolicyRMS(:,end), ...
    'VariableNames',{'sliceCoordinate','computedValue','referenceValue', ...
    'valueError','computedPolicy1','referencePolicy1','fullPolicyRMSE'});
writetable(slice,fullfile(out,'solution_slice.csv'));
physicalTime = T-tau';
timeErrors = table(physicalTime,timeValueError,timePolicyError, ...
    'VariableNames',{'physicalTime','valueRelativeL2','policyRelativeL2'});
writetable(timeErrors,fullfile(out,'time_errors.csv'));

 
t = flipud(physicalTime);
timeValueError = flipud(timeValueError);
timePolicyError = flipud(timePolicyError);
sliceValueAbs = fliplr(sliceValueAbs);
slicePolicyRMS = fliplr(slicePolicyRMS);
assert(max(abs(sliceValueAbs(:,1)-abs(Vs-Vrs))) < 1e-12);
assert(max(abs(slicePolicyRMS(:,1)-sqrt(mean((us-urs).^2,2)))) < 1e-12);
assert(all(sliceValueAbs(:,end)==0) && all(slicePolicyRMS(:,end)==0));

matlabVersion = version;
save(fullfile(out,'solution.mat'),'P','p','c','Pr','pr','cr','tau','T','N','d', ...
    'Vs','Vrs','us','urs','valueRelativeL2','policyRelativeL2','valueRMSE', ...
    'policyCoordinateRMSE','seed','matlabVersion','timeValueError', ...
    'timePolicyError','t','z','sliceValueAbs','slicePolicyRMS');

 
fig = figure('Visible','off','Color','w','Position',[100 100 1100 360]);
tiledlayout(fig,1,3,'Padding','compact','TileSpacing','compact');
plotSlice(z,Vs,Vrs,'(a) Value on slice');
plotSlice(z,1e3*us(:,1),1e3*urs(:,1),'(b) First control (\times10^{-3})');
plotTimeErrors(t,timeValueError,timePolicyError);
saveFigure(fig,out,'solution_errors');

 
blueMap = [242 249 252; 202 229 243; 142 196 222; 82 159 194; 40 125 164; 21 92 128; 10 52 81];
tealMap = [242 251 249; 199 235 225; 134 209 196; 71 181 166; 25 152 138; 9 116 105; 0 70 65];
maps = figure('Visible','off','Color','w','Position',[100 100 1100 360]);
tiledlayout(maps,1,2,'Padding','compact','TileSpacing','compact');
plotMap(t,z,1e3*sliceValueAbs,blueMap,'(a) Absolute value error (\times10^{-3})');
plotMap(t,z,1e4*slicePolicyRMS,tealMap,'(b) Full-policy RMS error (\times10^{-4})');
saveFigure(maps,out,'error_maps');
end

function plotSlice(z,computed,reference,heading)
ax = nexttile;
hold(ax,'on');
idx = 1:10:numel(z);
plot(ax,z,reference,'-','Color','#155C80','LineWidth',2.2);
plot(ax,z(idx),computed(idx),'o','Color','#C4542F','MarkerFaceColor','w', ...
    'MarkerSize',7,'LineWidth',1.8);
xlim(ax,[-3.2 3.2]);
xticks(ax,-3:1.5:3);
lo = min([reference;computed]);
hi = max([reference;computed]);
ylim(ax,[lo hi]+[-1 1]*0.08*(hi-lo));
xlabel(ax,'Slice coordinate {\it z}');
styleAxes(ax,heading);
addLegend(ax,'Reference','Computed');
end

function plotTimeErrors(t,valueError,policyError)
ax = nexttile;
hold(ax,'on');
plot(ax,t,100*valueError,'-','Color','#155C80','LineWidth',2.2);
plot(ax,t,100*policyError,'--','Color','#098375','LineWidth',2.4);
xlim(ax,[0 t(end)]);
xticks(ax,linspace(0,t(end),5));
peak = 100*max([valueError;policyError]);
ylim(ax,[0 0.05*ceil(1.04*peak/0.05)]);
xlabel(ax,'Physical time {\it t}');
styleAxes(ax,'(c) Relative L^2 errors (%)');
addLegend(ax,'Value','Full policy');
end

function plotMap(t,z,err,colors,heading)
ax = nexttile;
imagesc(ax,t,z,err);
axis(ax,'xy');
xlim(ax,[0 t(end)]);
xticks(ax,linspace(0,t(end),5));
ylim(ax,[-3 3]);
yticks(ax,-3:1.5:3);
xlabel(ax,'Physical time {\it t}');
ylabel(ax,'Slice coordinate {\it z}');
styleAxes(ax,heading);
colormap(ax,interp1(0:6,colors/255,linspace(0,6,256),'linear'));
colorbar(ax,'eastoutside','FontName','Times New Roman','FontSize',16, ...
    'Color','#253747','Box','off');
end

function addLegend(ax,left,right)
grid(ax,'on');
lg = legend(ax,left,right,'Location','southoutside','Orientation','horizontal', ...
    'Box','off','TextColor','#253747','FontSize',16);
lg.ItemTokenSize = [26 14];
end

function styleAxes(ax,heading)
ink = '#253747';
set(ax,'FontName','Times New Roman','FontSize',16,'FontWeight','normal', ...
    'LabelFontSizeMultiplier',1,'XColor',ink,'YColor',ink,'GridColor','#667985', ...
    'GridAlpha',0.15,'Box','off','TickDir','out','LineWidth',1.2,'Layer','top');
title(ax,heading,'Color',ink,'FontSize',17,'FontWeight','bold');
end

function saveFigure(fig,out,name)
exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(out,[name '.png']),'Resolution',200,'BackgroundColor','white');
close(fig);
end
