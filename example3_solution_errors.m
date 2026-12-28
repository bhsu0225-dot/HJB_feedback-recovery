function example3_solution_errors()
 
here = fileparts(mfilename('fullpath'));
addpath(here);
out = fullfile(here,'outputs','solution_errors');
if ~exist(out,'dir')
    mkdir(out);
end

 
d = 1000;
T = 2;
K = 20;
N = 2800;
M = 1536;
lambda = 1e-10;
trainingSeed = 2026101730;
testSeed = 2026101731;
testCount = 4096;
refK = 48;
refN = 10000;
refQ = 768;
proxyK = 40;
proxyN = 8000;
proxyQ = 640;
[kappa,w,tilt,beta,eta,gCos,gSin] = e3_model();
rootCheck = e3_selfcheck();
[reference,referenceTime] = e3_solve(refK,refN,T,refQ);
[proxy,proxyTime] = e3_solve(proxyK,proxyN,T,proxyQ);
[C,elapsed,history,minGram,maxCond,clipped,maxResidual,maxNorm] = ...
    e3_solve(K,N,T,M,lambda,trainingSeed);

 
rng(testSeed,'twister');
X = -pi+2*pi*rand(testCount,d);
[Vr,Ur,pr,sr,fr] = e3_evaluate(reference,X);
[Vp,Up] = e3_evaluate(proxy,X);
[V,U,p,s] = e3_evaluate(C,X);
classes = mod(0:d-1,numel(tilt))+1;
qr = 0.5*sr.*kappa-2*w;
lr = pr+tilt(classes);
away = abs(lr)>=0.01;
wrong = sign(U)~=sign(Ur);
referenceExcess = w.*U.^4+qr.*U.^2+lr.*U+w-fr;
valueError = V-Vr;
policyError = U-Ur;
valueRms = sqrt(mean(valueError.^2));
policyRms = sqrt(mean(policyError(:).^2));
policyAway = sqrt(mean(policyError(away).^2));
wellDisagreement = mean(wrong(:));
meanExcess = mean(referenceExcess(:));
maxExcess = max(referenceExcess(:));
wrongLoss = mean(referenceExcess(wrong));
wrongDistance = mean(abs(policyError(wrong)));
rightLoss = mean(referenceExcess(~wrong));
assert(min(referenceExcess(:))>=-1e-11 && clipped==0);
assert(all(isfinite([valueRms,policyRms,policyAway,wellDisagreement,meanExcess, ...
    maxExcess,minGram,maxCond,elapsed,wrongLoss,wrongDistance,rightLoss,maxResidual])));

 
[policyIntegral,switchProb,missProb,repeatIntegral,classRms,lowerRms,upperRms] = ...
    e3_split_rms(C,reference,d,testCount);
[referenceIntegral,referenceSwitch,~,referenceRepeat] = ...
    e3_split_rms(proxy,reference,d,testCount);
[proxyIntegral,~,~,proxyRepeat] = e3_split_rms(C,proxy,d,testCount);
valueRefDiff = sqrt(mean((Vp-Vr).^2));
fullRefDiff = sqrt(mean((Up(:)-Ur(:)).^2));
awayRefDiff = sqrt(mean((Up(away)-Ur(away)).^2));
refDisagreement = mean(sign(Up(:))~=sign(Ur(:)));

 
q = 0.5*s.*kappa-2*w;
ell = p+tilt(classes);
[globalValue,globalPolicy,stationaryResidual] = e3_minimum(q,ell,w,1.6);
local = projectedGradient(q,ell,w);
localValue = w.*local.^4+q.*local.^2+ell.*local+w;
localGap = localValue-globalValue;
assert(min(localGap(:))>=-1e-12 && stationaryResidual<=1e-10);
wrongLocal = mean(sign(local(:))~=sign(globalPolicy(:)));
meanLocal = mean(localGap(:));
maxLocal = max(localGap(:));
[gridMin,gridMax] = checkControlGrid(C);
[selected,selectedRows] = checkCombinations(X,q,ell,w,globalValue,localValue,local,out);

 
coordinateRms = sqrt(mean(policyError.^2,1));
coordinateAway = zeros(1,d);
for j = 1:d
    coordinateAway(j) = sqrt(mean(policyError(away(:,j),j).^2));
end
awayClass = zeros(numel(tilt),1);
for j = 1:numel(tilt)
    err = policyError(:,j:numel(tilt):end);
    valid = away(:,j:numel(tilt):end);
    awayClass(j) = sqrt(mean(err(valid).^2));
end
plotSolutions(C,reference,V,Vr,classRms,awayClass,out);

 
referenceCheck = table(valueRefDiff,fullRefDiff,awayRefDiff,refDisagreement, ...
    referenceIntegral,referenceSwitch,referenceRepeat,policyIntegral,proxyIntegral, ...
    proxyRepeat,'VariableNames',{'value_reference_difference','full_policy_reference_difference', ...
    'policy_away_reference_difference','reference_well_disagreement','integrated_policy_difference', ...
    'integrated_well_disagreement','repeat_integral','particle_vs_reference','particle_vs_proxy', ...
    'particle_vs_proxy_repeat'});
writetable(referenceCheck,fullfile(out,'reference_check.csv'));
result = table(d,K,N,M,valueRms,policyRms,policyAway,wellDisagreement,meanExcess,maxExcess, ...
    minGram,maxCond,clipped,elapsed,T,refN,proxyN,refK,proxyK,refQ,proxyQ,wrongLoss, ...
    wrongDistance,rightLoss,maxResidual,policyIntegral,switchProb,missProb,repeatIntegral, ...
    lowerRms,upperRms,'VariableNames',{'dimension','K','N','M','value_rms','policy_rms', ...
    'policy_rms_away','well_disagreement','mean_profile_excess','max_profile_excess', ...
    'min_gram','max_gram_condition','projected_profiles','seconds','T','reference_N', ...
    'proxy_N','reference_K','proxy_K','reference_Q','proxy_Q','mean_wrong_well_profile_loss', ...
    'mean_wrong_well_control_distance','mean_right_well_profile_loss','max_linear_residual', ...
    'integrated_policy_rms','integrated_well_disagreement','cloud_miss_probability', ...
    'repeat_integral','switch_lower_rms','switch_upper_rms'});
writetable(result,fullfile(out,'solution_errors.csv'));
localCheck = table(wrongLocal,meanLocal,maxLocal,stationaryResidual,rootCheck, ...
    'VariableNames',{'wrong_well_rate','mean_profile_loss','max_profile_loss', ...
    'stationary_residual','degenerate_cubic_check'});
writetable(localCheck,fullfile(out,'local_global_comparison.csv'));
gridCheck = table(gridMin,gridMax,'VariableNames', ...
    {'minimum_grid_minus_global','maximum_grid_minus_global'});
writetable(gridCheck,fullfile(out,'global_minimum_check.csv'));
software = version;
save(fullfile(out,'solution_errors.mat'),'C','history','reference','proxy','d','T','K','N','M', ...
    'refK','refN','refQ','proxyK','proxyN','proxyQ','kappa','w','tilt','beta','eta','gCos','gSin', ...
    'V','Vr','valueRms','policyRms','policyAway','policyIntegral','switchProb','missProb', ...
    'wrongLoss','wrongDistance','rightLoss','wrongLocal','meanLocal','maxLocal','gridMin','gridMax', ...
    'selected','selectedRows','classRms','awayClass','referenceTime','proxyTime','elapsed', ...
    'minGram','maxCond','maxNorm','clipped','maxResidual','trainingSeed','testSeed','testCount', ...
    'software','lambda','valueError','coordinateRms','coordinateAway');
disp(result);
disp(referenceCheck);
disp(localCheck);
end

function local = projectedGradient(q,ell,w)
 
local = zeros(size(q));
for first = 1:8:size(q,2)
    cols = first:min(first+7,size(q,2));
    a = q(:,cols);
    b = ell(:,cols);
    h = 1./(12*w*1.6^2+2*abs(a));
    z = 1.05+zeros(size(a));
    for j = 1:500
        z = max(-1.6,min(1.6,z-((4*w.*z.^2+2*a).*z+b).*h));
    end
    local(:,cols) = z;
end
end

function [gridMin,gridMax] = checkControlGrid(C)
 
[kappa,w,tilt] = e3_model();
x = -pi+2*pi*((0:511)'+0.5)/512;
[~,D,D2] = e3_fourier(x,(size(C,1)-1)/2);
q = 0.5*(D2*C).*kappa-2*w;
ell = D*C+tilt;
minimum = e3_minimum(q,ell,w,1.6);
gridBest = inf(size(q));
for u = linspace(-1.6,1.6,4097)
    gridBest = min(gridBest,w*u^4+q*u^2+ell*u+w);
end
gridMin = min(gridBest(:)-minimum(:));
gridMax = max(gridBest(:)-minimum(:));
assert(gridMin>=-1e-11);
end

function [selected,rows] = checkCombinations(X,q,ell,w,globalValue,localValue,local,out)
 
[selectedGap,rows] = max(localValue(:,1:3)-globalValue(:,1:3),[],1);
rows = rows(:);
idx = sub2ind(size(X),rows,(1:3)');
selected = X(idx);
a = q(idx);
b = ell(idx);
assert(all(selectedGap>=-1e-12));
u1 = candidates(a(1),b(1),w);
u2 = candidates(a(2),b(2),w);
u3 = candidates(a(3),b(3),w);
 
[x,y] = ndgrid(u1,u2);
z = reshape(u3,1,1,[]);
first = w*x.^4 + a(1)*x.^2 + b(1)*x + w;
pairs = first + w*y.^4 + a(2)*y.^2 + b(2)*y + w;
triples = pairs + w*z.^4 + a(3)*z.^2 + b(3)*z + w;
dimension = [2;3];
counts = [numel(pairs);numel(triples)];
best = [min(pairs(:));min(triples(:))];
difference = zeros(2,1);
loss = zeros(2,1);
wrong = zeros(2,1);
for m = 2:3
    difference(m-1) = best(m-1)-sum(globalValue(idx(1:m)));
    loss(m-1) = sum(localValue(idx(1:m)))-best(m-1);
    wrong(m-1) = sum(sign(local(idx(1:m)))~=sign(-b(1:m)));
end
assert(max(abs(difference))<1e-11);
embedded = table(dimension,counts,difference,loss,wrong,repmat(rows(1),2,1), ...
    repmat(rows(2),2,1),[NaN;rows(3)],'VariableNames',{'embedded_dimension', ...
    'combinations','cartesian_minus_separated','single_start_loss', ...
    'wrong_well_coordinates','row_1','row_2','row_3'});
writetable(embedded,fullfile(out,'embedded_multiwell.csv'));
disp(embedded);
end

function u = candidates(q,ell,w)
r = roots([4*w,0,2*q,ell]);
r = real(r(abs(imag(r))<1e-9));
u = [-1.6;1.6;r(abs(r)<=1.6)];
end

function plotSolutions(C,reference,V,Vr,classRms,awayClass,out)
 
[kappa,w,tilt] = e3_model();
K = (size(C,1)-1)/2;
refK = (size(reference,1)-1)/2;
testCount = numel(V);
valueError = V-Vr;
[fig,blue,orange,teal] = e3_figure(560);
tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');

nexttile;
[sortedValue,ix] = sort(Vr);
plot(1:numel(Vr),sortedValue,'-','Color',blue,'LineWidth',2.4);
hold on;
plot(1:numel(Vr),V(ix),'--','Color',orange,'LineWidth',1.8);
xlim([-65 testCount+65]);
xticks(0:1000:4000);
yr = [min([Vr;V]) max([Vr;V])];
yr = yr+[-1 1]*diff(yr)*.06;
ylim(yr);
xlabel('State index (sorted)');
ylabel('Value');
title('(a) Values on the full sample');
grid on;
legend('Reference','Computed');

nexttile;
lineX = linspace(-pi,pi,2001)';
[~,D1,D21] = e3_fourier(lineX,K);
[~,Dr,D2r] = e3_fourier(lineX,refK);
pp1 = D1*C(:,1);
ss1 = D21*C(:,1);
[~,lineU] = e3_minimum(0.5*kappa*ss1-2*w,pp1+tilt(1),w,1.6);
ppr = Dr*reference(:,1);
ssr = D2r*reference(:,1);
[~,lineRef] = e3_minimum(0.5*kappa*ssr-2*w,ppr+tilt(1),w,1.6);
lineLocal = 1.05+zeros(size(lineX));
lineQ = 0.5*kappa*ss1-2*w;
lineL = pp1+tilt(1);
lineLip = 12*w*1.6^2+2*abs(lineQ);
for j = 1:500
    lineLocal = max(-1.6,min(1.6,lineLocal-(4*w*lineLocal.^3+2*lineQ.*lineLocal+lineL)./lineLip));
end
plot(lineX,lineRef,'-','Color',blue,'LineWidth',2.4);
hold on;
plot(lineX,lineU,'--','Color',orange,'LineWidth',1.8);
plot(lineX,lineLocal,':','Color',teal,'LineWidth',2.4);
xlim([-pi pi]);
xticks([-pi -pi/2 0 pi/2 pi]);
xticklabels({'-\pi','-\pi/2','0','\pi/2','\pi'});
ylim([-1.35 1.35]);
yticks(-1:1);
xlabel('First coordinate, x_1');
ylabel('First control');
title('(b) Global and local minimization');
grid on;
legend('Reference','Global','Local');

nexttile;
plot(sortedValue,1e6*valueError(ix),'.','Color',blue,'MarkerSize',4);

xlim(yr);
ey = 1e6*[min(valueError) max(valueError)];
ylim(ey+[-1 1]*diff(ey)*.08);
xlabel('Reference value');
ylabel('Value error (\times10^{-6})');
title('(c) Signed value errors');
grid on;

nexttile;
semilogy(1:8,classRms,'-o','Color',blue,'LineWidth',2,'MarkerSize',8, ...
    'MarkerFaceColor','w');
hold on;
semilogy(1:8,awayClass,'--s','Color',orange,'LineWidth',1.8,'MarkerSize',6, ...
    'MarkerFaceColor','w');
grid on;
xlim([.75 8.25]);
xticks(1:8);
emin = floor(log10(.75*min([classRms;awayClass])));
emax = ceil(log10(1.5*max([classRms;awayClass])));
ylim(10.^[emin emax]);
yticks(10.^(emin:emax));
set(gca,'YMinorTick','off','YMinorGrid','off');
xlabel('Coordinate class');
ylabel('Policy RMS error');
legend('Integrated','Sampled away');
title('(d) Policy errors by class');
set(findall(fig,'Type','axes'),'Box','off','TickDir','out');
exportgraphics(fig,fullfile(out,'solution_errors.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(out,'solution_errors.png'),'Resolution',180);
close(fig);
copyfile(fullfile(out,'solution_errors.png'),fullfile(out,'solution_errors_preview.png'));
end
