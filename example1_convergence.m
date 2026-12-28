function example1_convergence()
out = fullfile(fileparts(mfilename('fullpath')),'outputs','convergence');
if ~isfolder(out)
    mkdir(out);
end

%% 
% 1. Fix the two sets of test states, 
% and all time grids share these two sets of samples.
[d,T,B,R] = e1_data();
N = [20;40;80;160;320];
dt = T./N;
testCount = 16384;
seed = 20261017;
validationSeed = 20261027;
rng(seed,'twister');
X = randn(testCount,d);
rng(validationSeed,'twister');
Xvalidation = randn(testCount,d);

%% 
% 2. Physical time t = 0 corresponds to reversed time tau = T.
%  Use two sets of tolerances to check the reference solution.
[Pr,pr,cr] = e1_reference(T,2e-12);
[Vr,ur] = e1_evaluate(X,Pr,pr,cr,B,R);
[Vvalidation,uvalidation] = e1_evaluate(Xvalidation,Pr,pr,cr,B,R);
[Pcheck,pcheck,ccheck] = e1_reference(T,2e-10);
[Vp,up] = e1_evaluate(X,Pcheck,pcheck,ccheck,B,R);
referenceValueProxy = norm(Vr-Vp)/norm(Vr);
referencePolicyProxy = norm(ur-up,'fro')/norm(ur,'fro');

%% 
% 3. Each grid is independently advanced to t = 0,
%  comparing the value function and the entire policy vector.
valueError = zeros(size(N));
policyError = zeros(size(N));
coefficientError = zeros(size(N));
validationValueError = zeros(size(N));
validationPolicyError = zeros(size(N));
for j = 1:numel(N)
    [P,p,c] = e1_advance(N(j));
    P0 = P(:,:,end);
    p0 = p(:,end);
    c0 = c(end);

    [V,u] = e1_evaluate(X,P0,p0,c0,B,R);
    valueError(j) = norm(V-Vr)/norm(Vr);
    policyError(j) = norm(u-ur,'fro')/norm(ur,'fro');
    coefficientError(j) = norm(P0-Pr,'fro')/norm(Pr,'fro');

    [Vv,uv] = e1_evaluate(Xvalidation,P0,p0,c0,B,R);
    validationValueError(j) = norm(Vv-Vvalidation)/norm(Vvalidation);
    validationPolicyError(j) = norm(uv-uvalidation,'fro')/norm(uvalidation,'fro');
end
assert(all(isfinite([valueError;policyError;validationValueError;validationPolicyError])));
assert(max(referenceValueProxy,referencePolicyProxy) < min([valueError;policyError])/100);

valueOrder = observedOrder(valueError);
policyOrder = observedOrder(policyError);
validationValueOrder = observedOrder(validationValueError);
validationPolicyOrder = observedOrder(validationPolicyError);

results = table(N,dt,valueError,valueOrder,policyError,policyOrder,coefficientError);
validation = table(N,dt,validationValueError,validationValueOrder, ...
    validationPolicyError,validationPolicyOrder);
stateDimension = d;
controlDimension = d;
metadata = table(stateDimension,controlDimension,T,testCount,seed,validationSeed, ...
    referenceValueProxy,referencePolicyProxy);
writetable(results,fullfile(out,'convergence.csv'));
writetable(validation,fullfile(out,'independent_validation.csv'));
writetable(metadata,fullfile(out,'reference_check.csv'));
disp(results);
disp(validation);
disp(metadata);

matlabVersion = version;
save(fullfile(out,'convergence.mat'),'N','dt','d','T','testCount','seed', ...
    'validationSeed','valueError','valueOrder','policyError','policyOrder', ...
    'coefficientError','validationValueError','validationValueOrder', ...
    'validationPolicyError','validationPolicyOrder','referenceValueProxy', ...
    'referencePolicyProxy','matlabVersion');

fig = figure('Visible','off','Color','w','Position',[100 100 860 400]);
tiledlayout(fig,1,2,'Padding','compact','TileSpacing','compact');
plotError(dt,valueError,'o-','relative value error');
plotError(dt,policyError,'s-','relative full-policy error');
set(findall(fig,'Type','axes'),'FontName','Times New Roman','FontSize',11);
exportgraphics(fig,fullfile(out,'convergence.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(out,'convergence.png'),'Resolution',200);
close(fig);
end

function order = observedOrder(err)
order = [NaN;log2(err(1:end-1)./err(2:end))];
end

function plotError(dt,err,marker,description)
nexttile;
loglog(dt,err,marker,'LineWidth',1.4);
hold on;
loglog(dt,0.7*err(end)*dt/dt(end),'k--','LineWidth',1.1);
xlim([0.005 0.13]);
ylim([0.0004 0.016]);
xlabel('\Delta t');
ylabel(description);
legend('computed','slope 1','Location','southoutside','Orientation','horizontal');
grid on;
end
