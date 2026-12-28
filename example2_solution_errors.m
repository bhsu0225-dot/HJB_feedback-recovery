function example2_solution_errors()
 
out = fullfile(fileparts(mfilename('fullpath')),'outputs','solution_errors');
if ~isfolder(out)
    mkdir(out);
end

 
d = 1000;
T = 2;
K = [3;5;8;12];
M = [192;256;384;640];
N = [1600;1800;2000;2400];
seeds = [202610183;202610185;202610188;202610192];
lambda = 1e-10;
radius = 100;
testCount = 4096;
testSeed = 202610173;
loopSeed = 202610174;
pairs = 96;
steps = (200:100:800)';    
rng(testSeed,'twister');
X = -pi + 2*pi*rand(testCount,d);

 
Cref = e2_solve(24,4800,160,T,d);
Cproxy = e2_solve(20,3600,144,T,d);
[Vref,Uref,vref] = e2_policy(Cref,X);
[Vproxy,Uproxy] = e2_policy(Cproxy,X);
referenceValueProxy = sqrt(mean((Vproxy-Vref).^2));
referencePolicyProxy = sqrt(mean(angleError(Uproxy-Uref).^2,'all'));

 
valueError = zeros(size(K));
policyError = zeros(size(K));
profileError = zeros(size(K));
minGram = zeros(size(K));
maxGramCondition = zeros(size(K));
clippedProfiles = zeros(size(K));
defect = zeros(size(K));
runtime = zeros(size(K));
for j = 1:numel(K)
    timer = tic;
    [C,history,clippedProfiles(j),~,minGram(j),maxGramCondition(j),defect(j)] = ...
        e2_particles(K(j),N(j),M(j),T,d,seeds(j),radius,lambda);
    runtime(j) = toc(timer);
    [V,U,v] = e2_policy(C,X);
    valueError(j) = sqrt(mean((V-Vref).^2));
    profileError(j) = sqrt(mean((v-vref).^2,'all'));
    policyError(j) = sqrt(mean(angleError(U-Uref).^2,'all'));

    nodes = 512;
    if j == numel(K)
        nodes = [512;2048];
    end
    [holdingBound,gapBound,cLower] = e2_residual(history,T,nodes,steps,out,j==1);
end
assert(all(clippedProfiles == 0),'A slope was clipped.');
assert(all(isfinite([valueError,policyError,profileError,defect,minGram,maxGramCondition]),'all'));

 
[~,~,~,~,~,~,x0] = e2_model(d);
referenceInitial = mean(e2_evaluate(Cref,x0));
proxyInitial = mean(e2_evaluate(Cproxy,x0));
particleInitial = mean(e2_evaluate(C,x0));
[pairedCosts,raw,adjusted,minVariance,nestedDefect] = ...
    e2_closed_loop(history,T,steps,pairs,loopSeed);
totalGapBound = gapBound + holdingBound;
gapReference = mean(pairedCosts,1)' - referenceInitial;
pairedGains = e2_cost_report(out,steps,pairedCosts,raw,adjusted, ...
    particleInitial,referenceInitial,proxyInitial,loopSeed,minVariance, ...
    nestedDefect,cLower,holdingBound,totalGapBound);
e2_plot_cost(out,steps,gapReference,pairedGains);

 
z = linspace(-pi,pi,513)';
slice = repmat(x0,numel(z),1);
slice(:,1) = z;
[sliceValueRef,referenceAngles] = e2_policy(Cref,slice);
[sliceValue,computedAngles] = e2_policy(C,slice);
uRef = referenceAngles(:,1);
uHat = computedAngles(:,1);
valueSliceError = sliceValue - sliceValueRef;
policySliceError = angleError(uHat-uRef);
coordinate = (1:d)';
policyCoordinateRMS = sqrt(mean(angleError(U-Uref).^2,1))';
e2_figures(out,z,sliceValueRef,sliceValue,uRef,uHat,policyCoordinateRMS);

 
results = table(K,M,N,valueError,profileError,policyError,defect,minGram, ...
    maxGramCondition,clippedProfiles,runtime,seeds,'VariableNames', ...
    {'fourier_order','particles','steps','full_value_RMS','profile_value_RMS', ...
    'full_policy_RMS','maximum_stage_defect','minimum_gram_eigenvalue', ...
    'maximum_gram_condition','clipped_profiles','seconds','seed'});
writetable(results,fullfile(out,'particle_refinement.csv'));
writetable(table(z,sliceValueRef,sliceValue,valueSliceError,uRef,uHat,policySliceError), ...
    fullfile(out,'solution_error_slice.csv'));
writetable(table(coordinate,policyCoordinateRMS),fullfile(out,'policy_error_by_coordinate.csv'));
writetable(table(d,T,testCount,testSeed,loopSeed,pairs,referenceValueProxy,referencePolicyProxy), ...
    fullfile(out,'settings_reference_check.csv'));
matlabVersion = version;
save(fullfile(out,'solution_error_data.mat'),'C','Cref','Cproxy','d','T','K','M','N', ...
    'seeds','testCount','testSeed','loopSeed','pairs','steps','lambda','radius', ...
    'valueError','policyError','profileError','defect','minGram','maxGramCondition', ...
    'clippedProfiles','runtime','referenceValueProxy','referencePolicyProxy', ...
    'referenceInitial','proxyInitial','particleInitial','pairedCosts','pairedGains', ...
    'gapReference','holdingBound','totalGapBound','z','sliceValueRef','sliceValue', ...
    'uRef','uHat','policyCoordinateRMS','matlabVersion');
disp(results);
end

function err = angleError(delta)
err = atan2(sin(delta),cos(delta));
end
