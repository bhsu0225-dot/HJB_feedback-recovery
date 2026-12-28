function e2_joint(T,d,out)
 
K = (3:6)';
M = K.^3;
N = ceil(T*K.^4);
R = log(K+2);
lambda = 1e-10;

 
[~,fine] = e2_solve(32,9600,256,T,d);
[~,other] = e2_solve(24,4800,160,T,d);
[refV,refP,refQ] = alltime(other,fine);
clear other

value = zeros(size(K));
gradient = zeros(size(K));
curvature = zeros(size(K));
clips = zeros(size(K));
linearResidual = zeros(size(K));
for j = 1:numel(K)
    fprintf('Joint refinement: K=%d, N=%d\n',K(j),N(j));
    for trial = 1:3
        seed = 20261120 + trial + 10*j;
        [~,C,nClips,residual] = e2_particles(K(j),N(j),M(j),T,d,seed,R(j),lambda);
        assert(residual < 0.5/K(j)^2 && lambda <= K(j)^(-2));
        [v,p,q] = alltime(C,fine);
        value(j) = max(value(j),v);
        gradient(j) = max(gradient(j),p);
        curvature(j) = max(curvature(j),q);
        clips(j) = clips(j) + nClips;
        linearResidual(j) = max(linearResidual(j),residual);
    end
end

assert(all(isfinite([value,gradient,curvature,linearResidual]),'all'));
referenceValue = refV*ones(size(K));
referenceGradient = refP*ones(size(K));
referenceCurvature = refQ*ones(size(K));
report = table(K,M,N,R,value,gradient,curvature,clips,linearResidual, ...
    referenceValue,referenceGradient,referenceCurvature);
writetable(report,fullfile(out,'joint_derivatives.csv'));
disp(report);
end

function [value,gradient,curvature] = alltime(A,B)
 
n = size(A,3)-1;
m = size(B,3)-1;
w = size(A,1);
times = unique([(0:n)/n,(0:m)/m]);
k = 1:(size(B,1)-1)/2;
value = 0;
gradient = 0;
curvature = 0;

for t = times
    i = min(n-1,floor(n*t));
    j = min(m-1,floor(m*t));
    u = n*t-i;
    v = m*t-j;
    diffC = (1-v)*B(:,:,j+1) + v*B(:,:,j+2);
    diffC(1:w,:) = diffC(1:w,:) - ((1-u)*A(:,:,i+1) + u*A(:,:,i+2));
    amp = sqrt(2)*hypot(diffC(2:2:end,:),diffC(3:2:end,:));
    value = max(value,max(abs(diffC(1,:)) + sum(amp,1)));
    gradient = max(gradient,max(k*amp));
    curvature = max(curvature,max((k.^2)*amp));
end
end
