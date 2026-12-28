function [C,elapsed,history,minGram,maxCond,clipped,maxResidual,maxNorm] = ...
    e3_solve(K,N,T,pointCount,lambda,seed)
 
[kappa,w,tilt,beta,eta,gCos,gSin] = e3_model();
h = T/N;
C = zeros(2*K+1,numel(tilt));
C(2,:) = gCos/sqrt(2);
C(5,:) = gSin/sqrt(2);

assert(nargin==4 || nargin==6,'中点积分用四个参数；粒子推进用六个参数。');
useParticles = (nargin == 6);
if useParticles
    M = pointCount;
    rng(seed,'twister');
    history = zeros(2*K+1,numel(tilt),N+1);
    history(:,:,1) = C;
else
    Q = pointCount;
    x = -pi+2*pi*((0:Q-1)'+0.5)/Q;
    [F,D,D2] = e3_fourier(x,K);
    history = [];
end

minGram = Inf;
maxCond = 0;
maxNorm = 0;
clipped = 0;
maxResidual = 0;
start = tic;
for n = 1:N
    base = C;
    stage = C;
    for s = 1:3
        if useParticles
            x = -pi+2*pi*rand(M,1);
            [F,D,D2] = e3_fourier(x,K);
        end

 
        p = D*stage;
        r = D2*stage;
        q = 0.5*r.*kappa - 2*w;
        f = e3_minimum(q,p+tilt,w,1.6);
        f = f + eta.*(1-cos(x)) + 0.5*r.*beta;
        if useParticles
            gram = F'*F/M;
            A = gram + lambda*eye(2*K+1);
            b = F'*f/M;
            slope = A\b;
            residual = max(vecnorm(A*slope-b));
            assert(residual <= 1e-12,'The residual of the normal equation exceeds the tolerance.');
            maxResidual = max(maxResidual,residual);
            ev = eig(gram);
            minGram = min(minGram,min(ev));
            maxCond = max(maxCond,max(ev)/min(ev));

 
            norms = sqrt(sum(slope.^2,1));
            maxNorm = max(maxNorm,max(norms));
            clipped = clipped + nnz(norms>100);
            slope = slope.*min(1,100./max(norms,realmin));
        else
            slope = F'*f/Q;
        end

 
        if s == 1
            stage = base + h*slope;
        elseif s == 2
            stage = 0.75*base + 0.25*(stage+h*slope);
        else
            C = base/3 + 2*(stage+h*slope)/3;
        end
    end
    assert(all(isfinite(C(:))),'The coefficient is not a finite value.');
    if useParticles
        history(:,:,n+1) = C;
    end
end
elapsed = toc(start);
if ~useParticles
    minGram = 1;
    maxCond = 1;
end
end
