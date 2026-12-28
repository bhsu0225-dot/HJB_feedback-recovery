function [holdingBound,gapBound,cLower] = e2_residual(C,T,nodes,steps,out,firstRun)
 
[w,d,nLayers] = size(C);
K = (w-1)/2;
h = T/(nLayers-1);
[terminal,beta,nu,rho] = e2_initial(K,d);
assert(isequal(C(:,:,1),terminal),'Terminal data do not match.');
slope = diff(C,1,3)/h;

 
k = (1:K)';
curvature = sqrt(2)*sum(k.^2.*(abs(C(2:2:end,:,:)) + abs(C(3:2:end,:,:))),1);
cLower = min(rho - 0.5*nu.*curvature,[],'all');
c0 = floor(1e4*cLower)/1e4;
assert(c0 > 0,'Cannot bound the denominator away from zero.');
V2 = derivativeBound(C,2);
V3 = derivativeBound(C,3);
V4 = derivativeBound(C,4);
S1 = derivativeBound(slope,1);
S2 = derivativeBound(slope,2);
halfNu = max(nu)/2;
Ct = S1^2 + (halfNu*S2)^2;
Cx = V2^2 + (halfNu*V3)^2;
Mt = Ct/c0;
Mx = S2 + (max(beta)/2 + halfNu)*V4 + hypot(V3,halfNu*V4) + Cx/c0;
varianceBound = max(beta) + 2*max(nu);

 
nodes = nodes(:);
sampled = zeros(size(nodes));
signedMin = zeros(size(nodes));
signedMax = zeros(size(nodes));
for j = 1:numel(nodes)
    Q = nodes(j);
    [B,D,D2] = e2_basis(2*pi*(0:Q-1)'/Q,K);
    Hleft = e2_rhs(C(:,:,1),D,D2,beta,nu,rho);
    fprintf('Residual at K=%d, grid %d\n',K,Q);
    for n = 1:nLayers-1
        Hright = e2_rhs(C(:,:,n+1),D,D2,beta,nu,rho);
        s = B*slope(:,:,n);
        left = s - Hleft;
        right = s - Hright;
        lo = min(min(left,[],1),min(right,[],1));
        hi = max(max(left,[],1),max(right,[],1));
        sampled(j) = sampled(j) + h*mean(max(-lo,hi));
        signedMin(j) = signedMin(j) + h*mean(lo);
        signedMax(j) = signedMax(j) + h*mean(hi);
        Hleft = Hright;
    end
end

 
space = T*(2*pi./nodes).^2*Mx/8;
time = T*h^2*Mt/8*ones(size(nodes));
valueBound = sampled + space + time;
lower = -signedMax - space - time;
upper = -signedMin + space + time;
continuousGapBound = upper - lower;
gapBound = continuousGapBound(end);
dt = T./steps;
holdingBound = T*((Ct+Cx)*dt.^2/3 + Cx*varianceBound*dt/2)/c0;
assert(all(isfinite([valueBound;continuousGapBound;holdingBound])));
assert(all(continuousGapBound <= 2*valueBound+1e-14 & continuousGapBound >= 0));

 
constants = table(K,cLower,c0,V2,V3,V4,S1,S2,Ct,Cx,Mt,Mx,varianceBound);
K = K*ones(size(nodes));
bounds = table(K,nodes,sampled,space,time,valueBound,lower,upper,continuousGapBound);
file1 = fullfile(out,'derivative_bounds.csv');
file2 = fullfile(out,'residual_bounds.csv');
if firstRun
    writetable(constants,file1);
    writetable(bounds,file2);
else
    writetable(constants,file1,'WriteMode','append','WriteVariableNames',false);
    writetable(bounds,file2,'WriteMode','append','WriteVariableNames',false);
end
end

function bound = derivativeBound(C,j)
k = (1:(size(C,1)-1)/2)';
amplitude = hypot(C(2:2:end,:,:),C(3:2:end,:,:));
bound = max(sqrt(2)*sum(k.^j.*amplitude,1),[],'all');
end
