function example3_convergence()
 
here = fileparts(mfilename('fullpath'));
addpath(here);
out = fullfile(here,'outputs','convergence');
if ~exist(out,'dir')
    mkdir(out);
end

 
d = 1000;
T = 2;
K = 20;
Q = 512;
steps = [200;400;800;1600;3200];
dt = T./steps;
referenceSteps = 25600;
seed = 2026101703;
validationSeed = 2026101713;
testCount = 16384;
e3_selfcheck();
[reference,referenceTime] = e3_solve(K,referenceSteps,T,Q);
[proxy,proxyTime] = e3_solve(K,referenceSteps/2,T,Q);
[finer,finerTime] = e3_solve(K,2*referenceSteps,T,Q);
[proxyGap,~,~,proxyRepeat] = e3_split_rms(proxy,reference,d,testCount);
[finerGap,~,~,finerRepeat] = e3_split_rms(reference,finer,d,testCount);

 
n = numel(steps);
coefficients = zeros(size(reference,1),size(reference,2),n);
elapsed = zeros(n,1);
integrated = zeros(n,1);
switchProb = zeros(n,1);
miss = zeros(n,1);
repeat = zeros(n,1);
finerError = zeros(n,1);
finerRepeatRms = zeros(n,1);
lowerRms = zeros(n,1);
upperRms = zeros(n,1);
for j = 1:n
    [C,elapsed(j)] = e3_solve(K,steps(j),T,Q);
    coefficients(:,:,j) = C;
    [integrated(j),switchProb(j),miss(j),repeat(j),~,lowerRms(j),upperRms(j)] = ...
        e3_split_rms(C,reference,d,testCount);
    [finerError(j),~,~,finerRepeatRms(j)] = e3_split_rms(C,finer,d,testCount);
end

 
[valueError,policyError,awayError,wellError,awayRate] = ...
    testCloud(reference,cat(3,coefficients,proxy),seed,d,testCount);
referenceValueDifference = valueError(end);
referencePolicyDifference = awayError(end);
valueError = valueError(1:n);
policyError = policyError(1:n);
awayError = awayError(1:n);
wellError = wellError(1:n);
[validationValueError,validationPolicyError,validationAwayError,validationWellDisagreement] = ...
    testCloud(reference,coefficients,validationSeed,d,testCount);

valueOrder = order(valueError);
awayOrder = order(awayError);
integratedOrder = order(integrated);
finerOrder = order(finerError);
assert(all(isfinite([valueError;policyError;awayError;wellError;elapsed])));
assert(all(isfinite([valueOrder(2:end);awayOrder(2:end)])));
assert(all(isfinite([validationValueError;validationPolicyError;validationAwayError])));

 
result = table(steps,dt,valueError,policyError,awayError,wellError,valueOrder,awayOrder, ...
    elapsed,integrated,integratedOrder,switchProb,miss,miss.^2,repeat,finerError, ...
    finerOrder,finerRepeatRms,lowerRms,upperRms,'VariableNames', ...
    {'N','dt','value_rms','policy_rms','policy_rms_away','well_disagreement', ...
    'value_order','policy_away_order','seconds','integrated_policy_rms', ...
    'integrated_policy_order','integrated_well_disagreement','cloud_miss_probability', ...
    'both_clouds_miss_probability','repeat_integral','finer_integrated_rms', ...
    'finer_integrated_order','finer_repeat_integral','switch_lower_rms','switch_upper_rms'});
writetable(result,fullfile(out,'time_convergence.csv'));
validation = table(steps,dt,validationValueError,validationPolicyError,validationAwayError, ...
    validationWellDisagreement,order(validationValueError),order(validationAwayError), ...
    'VariableNames',{'N','dt','value_rms','policy_rms','policy_rms_away', ...
    'well_disagreement','value_order','policy_away_order'});
writetable(validation,fullfile(out,'independent_validation.csv'));
refCheck = table(K,Q,referenceSteps,testCount,seed,validationSeed,referenceValueDifference, ...
    referencePolicyDifference,awayRate,referenceTime+proxyTime,referenceSteps/2,proxyGap, ...
    proxyRepeat,2*referenceSteps,finerGap,finerRepeat,finerTime,d,T,'VariableNames', ...
    {'K','Q','reference_N','test_count','seed','validation_seed','value_reference_difference', ...
    'policy_away_reference_difference','away_rate','reference_seconds','proxy_N', ...
    'proxy_integrated_difference','proxy_repeat_integral','finer_N', ...
    'finer_integrated_difference','finer_repeat_integral','finer_seconds','d','T'});
writetable(refCheck,fullfile(out,'reference_check.csv'));
software = version;
[kappa,w,tilt,beta,eta,gCos,gSin] = e3_model();
save(fullfile(out,'time_convergence.mat'),'steps','dt','valueError','policyError', ...
    'awayError','wellError','valueOrder','awayOrder','integrated','integratedOrder', ...
    'switchProb','miss','repeat','lowerRms','upperRms','finerError','finerOrder', ...
    'reference','proxy','finer','coefficients','d','T','K','Q','software','seed', ...
    'kappa','w','tilt','beta','eta','gCos','gSin','referenceSteps','testCount', ...
    'validationSeed','validationValueError','validationPolicyError','validationAwayError', ...
    'validationWellDisagreement','referenceValueDifference','referencePolicyDifference');
e3_plot_convergence(dt,valueError,integrated,policyError,awayError,out);
e3_plot_switches(coefficients(:,:,steps==800),reference,steps,integrated,policyError, ...
    out,800,referenceSteps);
disp(result);
disp(validation);
disp(refCheck);
end

function slope = order(err)
 
slope = [NaN;log2(err(1:end-1)./err(2:end))];
end

function [valueRms,policyRms,awayRms,wrongRate,awayRate] = ...
    testCloud(reference,coefficients,seed,d,testCount)
 
[kappa,w,tilt] = e3_model();
nClass = numel(tilt);
assert(mod(d,nClass)==0);
rng(seed,'twister');
X = -pi+2*pi*rand(testCount,d);
K = (size(reference,1)-1)/2;
n = size(coefficients,3);
allC = cat(3,reference,coefficients);
valueSum = zeros(n,1);
policySum = zeros(n,1);
awaySum = zeros(n,1);
wrongCount = zeros(n,1);
awayCount = 0;
for start = 1:128:testCount
    rows = start:min(testCount,start+127);
    values = zeros(numel(rows),n+1);
    for j = 1:nClass
      
        x = X(rows,j:nClass:d);
        [F,D,D2] = e3_fourier(x(:),K);
        B = reshape(allC(:,j,:),2*K+1,n+1);
        scalarValues = reshape(F*B,numel(rows),[],n+1);
        values = values + reshape(sum(scalarValues,2),numel(rows),n+1);
        ell = D*B+tilt(j);
        q = 0.5*kappa*(D2*B)-2*w;
        [~,U] = e3_minimum(q,ell,w,1.6);
        away = abs(ell(:,1))>=0.01;
        awayCount = awayCount + nnz(away);
        err = (U(:,2:end)-U(:,1)).^2;
        policySum = policySum + sum(err,1)';
        awaySum = awaySum + sum(err(away,:),1)';
        wrongCount = wrongCount + sum(sign(U(:,2:end))~=sign(U(:,1)),1)';
    end
    valueSum = valueSum + sum(((values(:,2:end)-values(:,1))/d).^2,1)';
end
assert(awayCount>0);
valueRms = sqrt(valueSum./testCount);
policyRms = sqrt(policySum./(d*testCount));
awayRms = sqrt(awaySum./awayCount);
wrongRate = wrongCount./(d*testCount);
awayRate = awayCount/(d*testCount);
end
