function [E,switchProb,missProb,repeat,byClass,lowerRms,upperRms] = ...
    e3_split_rms(C,reference,d,testCount)
 
[kappa,w,tilt] = e3_model();
nClass = numel(tilt);
assert(mod(d,nClass)==0 && size(C,2)==nClass && size(reference,2)==nClass);
[E,probs,byClass] = integratePolicy(C,reference,8192,128);
[repeat,secondProbs,repeatClass] = integratePolicy(C,reference,16384,192);
assert(abs(E-repeat)<1e-10 && max(abs(byClass-repeatClass))<1e-9);
assert(max(abs(probs-secondProbs))<1e-12);
switchProb = mean(probs);
missProb = exp((d/nClass)*testCount*sum(log1p(-probs)));

if nargout <= 5
    return
end

 
curvature = max(derivativeBound(C,2)',derivativeBound(reference,2)');
c = 2*w-0.5*kappa.*curvature;
assert(all(c>0));
rows = max(size(C,1),size(reference,1));
C(end+1:rows,:) = 0;
reference(end+1:rows,:) = 0;
dq = 0.5*kappa.*derivativeBound(C-reference,2)';
dl = derivativeBound(C-reference,1)';
same = (3.2*dq+dl)./(4*c);
lowerRms = sqrt(mean((2*c./w).*probs));
upperRms = sqrt(mean(3.2^2*probs+(1-probs).*same.^2));
assert(lowerRms<=E+1e-10 && E<=upperRms+1e-10);
end

function [rmsErr,probs,byClass] = integratePolicy(C,reference,nx,ng)
 
[kappa,w,tilt] = e3_model();
k = (1:ng-1)';
b = k./sqrt(4*k.^2-1);
[V,D] = eig(diag(b,1)+diag(b,-1));
nodes = diag(D);
weights = 2*V(1,:)'.^2;

probs = zeros(numel(tilt),1);
byClass = zeros(numel(tilt),1);
for j = 1:numel(tilt)
    r = splitPoints(C(:,j),tilt(j),kappa,w,nx);
    t = splitPoints(reference(:,j),tilt(j),kappa,w,nx);
    edges = unique([-pi;r(:);t(:);pi]);
    half = diff(edges)/2;
    mid = edges(1:end-1)+half;

     left = quarticTerms(C(:,j),mid,tilt(j),kappa,w);
    right = quarticTerms(reference(:,j),mid,tilt(j),kappa,w);
    mismatch = left.*right<0;
    probs(j) = sum(half(mismatch))/pi;
    X = nodes*half'+mid';
    [l1,q1] = quarticTerms(C(:,j),X(:),tilt(j),kappa,w);
    [l2,q2] = quarticTerms(reference(:,j),X(:),tilt(j),kappa,w);
    delta = globalPolicy(l1,q1,w)-globalPolicy(l2,q2,w);
    byClass(j) = sqrt(weights'*reshape(delta.^2,ng,[])*half/(2*pi));
end
rmsErr = sqrt(mean(byClass.^2));
end

function rootsOut = splitPoints(c,tilt,kappa,w,nx)
 
L1 = derivativeBound(c,1);
L2 = derivativeBound(c,2);
L3 = derivativeBound(c,3);
assert(0.5*kappa*L2-2*w<0);
assert(4*w*1.6^3+2*(-0.5*kappa*L2-2*w)*1.6 > abs(tilt)+L1);
x = linspace(-pi,pi,nx+1)';
mid = (x(1:end-1)+x(2:end))/2;
[f,~,slope] = quarticTerms(c,mid,tilt,kappa,w);
assert(all(max(abs(f)-L2*pi/nx,abs(slope)-L3*pi/nx)>1e-11));
v = quarticTerms(c,x,tilt,kappa,w);
assert(min(abs(v))>1e-13);
where = find(v(1:end-1).*v(2:end)<0);
rootsOut = zeros(size(where));
for i = 1:numel(where)
    k = where(i);
    rootsOut(i) = fzero(@(y)quarticTerms(c,y,tilt,kappa,w),x(k:k+1));
end
end

function [ell,q,r] = quarticTerms(c,x,tilt,kappa,w)
 
k = 1:((length(c)-1)/2);
cs = cos(x(:)*k);
sn = sin(x(:)*k);
p = sqrt(2)*((-sn.*k)*c(2:2:end)+(cs.*k)*c(3:2:end));
r = -sqrt(2)*((cs.*(k.^2))*c(2:2:end)+(sn.*(k.^2))*c(3:2:end));
ell = p+tilt;
q = 0.5*kappa*r-2*w;
end

function u = globalPolicy(ell,q,w)
 
lo = sqrt(-q/(2*w));
hi = 1.6*ones(size(lo));
for i = 1:56
    y = (lo+hi)/2;
    pos = 4*w*y.^3+2*q.*y-abs(ell)>0;
    lo(~pos) = y(~pos);
    hi(pos) = y(pos);
end
u = (lo+hi)/2;
u(ell>=0) = -u(ell>=0);
end

function v = derivativeBound(C,j)
k = (1:((size(C,1)-1)/2))';
v = sqrt(2)*sum(k.^j.*hypot(C(2:2:end,:),C(3:2:end,:)),1);
end
