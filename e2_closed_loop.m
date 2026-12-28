function [pairedCosts,raw,adjusted,minVariance,nestedDefect] = ...
    e2_closed_loop(history,T,steps,pairs,seed)
 
d = size(history,2);
[beta,nu,rho,c1,c2,c3,x0] = e2_model(d);
Vhat = mean(e2_evaluate(history(:,:,end),x0));
rng(seed,'twister');

 
finest = steps(end);
increments = sqrt(T/finest)*randn(pairs,d,finest);
[paths,times,ticks] = bridgeGrid(increments,T,steps);
terminalW = sum(increments,3);
raw = zeros(2*pairs,numel(steps));
adjusted = zeros(size(raw));
pairedCosts = zeros(pairs,numel(steps));
minVariance = Inf;
nestedDefect = 0;

for j = 1:numel(steps)
    N = steps(j);
    dt = T/N;
    fprintf('Holding grid: %d decisions\n',N);
    nested = mod(finest,N) == 0;
    if nested
        block = finest/N;
    else
        [ok,knots] = ismember(0:ticks/N:ticks,times);
        assert(all(ok));
    end

    X = repmat(x0,2*pairs,1);
    cost = zeros(2*pairs,1);
    martingale = zeros(2*pairs,1);
    expectedChange = zeros(2*pairs,1);
    totalW = zeros(pairs,d);
    C = history(:,:,end);
    for n = 1:N
        if nested
            index = (n-1)*block + (1:block);
            halfW = sum(increments(:,:,index),3);
        else
            halfW = paths(:,:,knots(n+1)) - paths(:,:,knots(n));
        end
        totalW = totalW + halfW;
        W = [halfW; -halfW];

       
        tauIndex = (N-n)*(size(history,3)-1)/N;
        lower = floor(tauIndex);
        weight = tauIndex-lower;
        nextC = (1-weight)*history(:,:,lower+1) + weight*history(:,:,lower+2);

        
        [v,p,q] = fourierJet(C,X);
        c = rho + 0.5*nu.*q;
        assert(all(c > 0,'all'));
        mag = sqrt(p.^2+c.^2);
        oneMinusCos = 1-c./mag;
        variance = beta + nu.*oneMinusCos;
        sigma = sqrt(variance);
        minVariance = min(minVariance,min(variance,[],'all'));
        cost = cost + dt*mean(rho.*oneMinusCos,2);
        martingale = martingale + mean(p.*sigma.*W,2);
 
        center = X-dt*p./mag;
        expected = gaussianMean(nextC,center,dt*variance);
        expectedChange = expectedChange + mean(dt*rho.*oneMinusCos + expected-v,2);
        X = mod(center + sigma.*W + pi,2*pi)-pi;
        C = nextC;
    end
    raw(:,j) = cost + mean(c1.*cos(X) + c2.*sin(2*X) + c3.*cos(3*X),2);
    adjusted(:,j) = raw(:,j)-martingale;
    Z = Vhat + expectedChange;
    pairedCosts(:,j) = (Z(1:pairs)+Z(pairs+1:end))/2;
    nestedDefect = max(nestedDefect,max(abs(totalW-terminalW),[],'all'));
end
assert(nestedDefect < 1e-12,'Brownian levels do not agree.');
assert(all(isfinite(pairedCosts),'all'));
end

function [paths,times,ticks] = bridgeGrid(increments,T,steps)
 
[pairs,d,N] = size(increments);
ticks = N;
for n = steps'
    ticks = lcm(ticks,n);
end
times = 0;
for n = steps'
    times = union(times,0:ticks/n:ticks);
end
[ok,base] = ismember(0:ticks/N:ticks,times);
assert(all(ok));
paths = zeros(pairs,d,numel(times));
paths(:,:,base(2:end)) = cumsum(increments,3);
for j = 1:N
    right = base(j+1);
    for k = base(j)+1:right-1
        dt = times(k)-times(k-1);
        ratio = dt/(times(right)-times(k-1));
        paths(:,:,k) = paths(:,:,k-1) + ratio*(paths(:,:,right)-paths(:,:,k-1)) ...
            + sqrt((T/ticks)*dt*(1-ratio))*randn(pairs,d);
    end
end
end

function ev = gaussianMean(C,center,variance)
 
ev = repmat(C(1,:),size(center,1),1);
 
a = cos(center);
b = sin(center);
ak = a;
bk = b;
g = exp(-0.5*variance);
ratio = g;
r = g.^2;
damping = g;
for k = 1:(size(C,1)-1)/2
    ev = ev+sqrt(2)*damping.*(ak.*C(2*k,:)+bk.*C(2*k+1,:));
    t = ak.*a-bk.*b;
    bk = ak.*b+bk.*a;
    ak = t;
    ratio = ratio.*r;
    damping = damping.*ratio;
end
end

function [v,p,q] = fourierJet(C,x)
 
a = cos(x);
b = sin(x);
ak = a;
bk = b;
v = repmat(C(1,:),size(x,1),1);
p = zeros(size(x));
q = p;
for k = 1:(size(C,1)-1)/2
    term = sqrt(2)*(ak.*C(2*k,:)+bk.*C(2*k+1,:));
    v = v+term;
    p = p+sqrt(2)*k*(-bk.*C(2*k,:)+ak.*C(2*k+1,:));
    q = q-k^2*term;
    t = ak.*a-bk.*b;
    bk = ak.*b+bk.*a;
    ak = t;
end
end
