function pairedGains = e2_cost_report(out,steps,pairedCosts,raw,adjusted, ...
    Vhat,Vref,Vproxy,seed,minVariance,nestedDefect,cLower,holdingBound,totalGapBound)
 
pairs = size(pairedCosts,1);
[ok,rows] = ismember([200 400 800],steps);
assert(all(ok));
i = rows(1);
j = rows(2);
k = rows(3);
pairedGains = -diff(pairedCosts(:,rows),1,2);
gains = table((1:pairs)',pairedGains(:,1),pairedGains(:,2), ...
    'VariableNames',{'pair','gain200to400','gain400to800'});
writetable(gains,fullfile(out,'paired_gains.csv'));

 
heldCost = mean(pairedCosts,1)';
heldSE = std(pairedCosts,0,1)'/sqrt(pairs);
gapParticle = heldCost-Vhat;
gapReference = heldCost-Vref;
[valid,coarse] = ismember(steps/2,steps);
deltas = pairedCosts(:,valid)-pairedCosts(:,coarse(valid));
ext = pairedCosts(:,valid)+deltas;
difference = nan(size(steps));
differenceSE = nan(size(steps));
extrapolated = nan(size(steps));
extrapolatedSE = nan(size(steps));
difference(valid) = mean(deltas,1)';
differenceSE(valid) = std(deltas,0,1)'/sqrt(pairs);
extrapolated(valid) = mean(ext,1)';
extrapolatedSE(valid) = std(ext,0,1)'/sqrt(pairs);
extendedGapParticle = extrapolated-Vhat;
extendedGapReference = extrapolated-Vref;
assert(norm(mean(pairedGains,1)' + difference([j;k]),inf) < 1e-12);
assert(norm(std(pairedGains,0,1)'/sqrt(pairs)-differenceSE([j;k]),inf) < 1e-12);
held = table(steps,heldCost,heldSE,gapParticle,gapReference,difference, ...
    differenceSE,extrapolated,extrapolatedSE,extendedGapParticle, ...
    extendedGapReference,holdingBound,totalGapBound);
writetable(held,fullfile(out,'held_policy.csv'));
disp(held);

% 保留直接路径估计和扣除鞅项后的估计，以便独立核对。
[rawMean,rawSE] = paired(raw);
[costMean,costSE] = paired(adjusted);
levels = table(steps,rawMean,rawSE,costMean,costSE,costMean-Vhat,costMean-Vref, ...
    'VariableNames',{'euler_steps','raw_cost','raw_SE','adjusted_cost', ...
    'adjusted_SE','gap_value','gap_reference'});
writetable(levels,fullfile(out,'closed_loop_levels.csv'));

[JR,SE] = paired(2*adjusted(:,k)-adjusted(:,j));
[JRraw,SEraw] = paired(2*raw(:,k)-raw(:,j));
[diffFine,SEdiff] = paired(adjusted(:,k)-adjusted(:,j));
[diffCoarse,SEcoarse] = paired(adjusted(:,j)-adjusted(:,i));
summary = table(JR,SE,JR-Vhat,JR-Vref,Vhat,Vref,abs(Vref-Vproxy), ...
    diffFine,SEdiff,diffCoarse,SEcoarse,JRraw,SEraw,minVariance,nestedDefect, ...
    pairs,seed,cLower,'VariableNames',{'richardson_cost','paired_SE','gap_value', ...
    'gap_reference','particle_value','reference_value','reference_proxy', ...
    'fine_step_difference','fine_difference_SE','coarse_step_difference', ...
    'coarse_difference_SE','raw_richardson_cost','raw_paired_SE', ...
    'minimum_variance','nested_sum_defect','antithetic_pairs','seed', ...
    'feedback_denominator_lower_bound'});
writetable(summary,fullfile(out,'closed_loop_summary.csv'));
end

function [average,se] = paired(samples)
pairs = size(samples,1)/2;
v = (samples(1:pairs,:) + samples(pairs+1:end,:))/2;
average = mean(v,1)';
se = std(v,0,1)'/sqrt(pairs);
end
