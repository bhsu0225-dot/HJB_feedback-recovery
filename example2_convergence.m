function example2_convergence()
 
out = fullfile(fileparts(mfilename('fullpath')),'outputs','convergence');
if ~isfolder(out)
    mkdir(out);
end

 
d = 1000;
T = 2;
K = 12;
Q = 128;
steps = [100;200;400;800;1600];
h = T./steps;
referenceSteps = 25600;
testCount = 16384;
seed = 202610172;
validationSeed = 202610182;
Cref = e2_solve(K,referenceSteps,Q,T,d);
Cproxy = e2_solve(K,2*referenceSteps,Q,T,d);

 
coefficients = zeros(2*K+1,d,numel(steps));
runtime = zeros(size(steps));
for j = 1:numel(steps)
    timer = tic;
    coefficients(:,:,j) = e2_solve(K,steps(j),Q,T,d);
    runtime(j) = toc(timer);
end

 
[valueError,policyError,referenceValueProxy,referencePolicyProxy] = ...
    testErrors(Cref,coefficients,testCount,seed,Cproxy);
[validationValueError,validationPolicyError] = ...
    testErrors(Cref,coefficients,testCount,validationSeed);

valueOrder = [NaN;log(valueError(1:end-1)./valueError(2:end))/log(2)];
policyOrder = [NaN;log(policyError(1:end-1)./policyError(2:end))/log(2)];
validationValueOrder = [NaN;log2(validationValueError(1:end-1)./validationValueError(2:end))];
validationPolicyOrder = [NaN;log2(validationPolicyError(1:end-1)./validationPolicyError(2:end))];
assert(all(isfinite([valueError,policyError,validationValueError,validationPolicyError]),'all'));
assert(all(isfinite([valueOrder(2:end),policyOrder(2:end)]),'all'));

 
results = table(steps,h,valueError,valueOrder,policyError,policyOrder,runtime, ...
    'VariableNames',{'steps','time_step','value_RMS','value_order','policy_RMS','policy_order','seconds'});
validation = table(steps,h,validationValueError,validationValueOrder, ...
    validationPolicyError,validationPolicyOrder);
settings = table(d,T,K,Q,referenceSteps,testCount,seed,validationSeed, ...
    referenceValueProxy,referencePolicyProxy);
writetable(results,fullfile(out,'time_convergence.csv'));
writetable(validation,fullfile(out,'independent_validation.csv'));
writetable(settings,fullfile(out,'settings_reference_check.csv'));
matlabVersion = version;
save(fullfile(out,'convergence_data.mat'),'steps','h','valueError','policyError', ...
    'valueOrder','policyOrder','validationValueError','validationPolicyError', ...
    'validationValueOrder','validationPolicyOrder','runtime','d','T','K','Q', ...
    'referenceSteps','testCount','seed','validationSeed','referenceValueProxy', ...
    'referencePolicyProxy','Cref','Cproxy','coefficients','matlabVersion');
disp(results);
disp(validation);
plotOrders(h,valueError,policyError,out);

 
e2_joint(T,d,out);
end

function [errV,errU,refV,refU] = testErrors(Cref,C,testCount,seed,Cproxy)
rng(seed,'twister');
d = size(Cref,2);
X = -pi + 2*pi*rand(testCount,d);
[Vref,Uref] = e2_policy(Cref,X);
errV = zeros(size(C,3),1);
errU = zeros(size(C,3),1);
for j = 1:size(C,3)
    [V,U] = e2_policy(C(:,:,j),X);
    errV(j) = sqrt(mean((V-Vref).^2));
    errU(j) = angleRMS(U-Uref);
end
if nargin == 5
    [V,U] = e2_policy(Cproxy,X);
    refV = sqrt(mean((V-Vref).^2));
    refU = angleRMS(U-Uref);
end
end

function err = angleRMS(delta)
 
err = sqrt(mean(atan2(sin(delta),cos(delta)).^2,'all'));
end

function plotOrders(h,valueError,policyError,out)
f=figure('Visible','off','Color','w','Position',[100 100 920 400]);
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
nexttile;
loglog(h,valueError,'o-','LineWidth',1.4);
hold on;
loglog(h,valueError(end)*(h/h(end)).^3,'k--','LineWidth',1);
xlim([0.001 0.025]);
xlabel('Time step');
ylabel('Full value RMS error');
legend('Measured','Order 3','Location','southoutside','Orientation','horizontal');
grid on;
nexttile;
loglog(h,policyError,'s-','LineWidth',1.4);
hold on;
loglog(h,policyError(end)*(h/h(end)).^3,'k--','LineWidth',1);
xlim([0.001 0.025]);
xlabel('Time step');
ylabel('Full policy angular RMS error');
legend('Measured','Order 3','Location','southoutside','Orientation','horizontal');
grid on;
set(findall(f,'Type','axes'),'FontName','Times','FontSize',11);
exportgraphics(f,fullfile(out,'time_convergence.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(out,'time_convergence.png'),'Resolution',150);
close(f);
end
