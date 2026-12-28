function [C,history,clips,maxResidual,minGram,maxCondition,maxDefect] = ...
    e2_particles(K,N,M,T,d,seed,radius,lambda)
 
[C,beta,nu,rho] = e2_initial(K,d);
rng(seed,'twister');
h = T/N;
history = zeros(2*K+1,d,N+1);
history(:,:,1) = C;

 
clips = 0;
maxResidual = 0;
minGram = Inf;
maxCondition = 0;
maxDefect = 0;
xq = -pi + 2*pi*((0:255)' + 0.5)/256;
[Bq,Dq,D2q] = e2_basis(xq,K);

for n = 1:N
    base = C;
    for stage = 1:3
        x = -pi + 2*pi*rand(M,1);
        [B,D,D2] = e2_basis(x,K);
        H = e2_rhs(C,D,D2,beta,nu,rho);

 
        G = (B'*B)/M;
        A = G + lambda*eye(2*K+1);
        rhs = (B'*H)/M;
        F = A\rhs;
        maxResidual = max(maxResidual,max(vecnorm(A*F-rhs)));
        assert(maxResidual <= 1e-12,'Normal equation residual too large.');

 
        scale = min(1,radius./max(sqrt(sum(F.^2,1)),realmin));
        F = F.*scale;
        clips = clips + nnz(scale < 1);

        if nargout > 4
            ev = eig(G);
            minGram = min(minGram,min(ev));
            maxCondition = max(maxCondition,max(ev)/min(ev));
            Hq = e2_rhs(C,Dq,D2q,beta,nu,rho);
            defect = Hq - Bq*((Bq'*Hq)/256);
            maxDefect = max(maxDefect,sqrt(mean(defect.^2,'all')));
        end

 
        if stage == 1
            C = base + h*F;
        elseif stage == 2
            C = 0.75*base + 0.25*(C + h*F);
        else
            C = base/3 + (2/3)*(C + h*F);
        end
    end
    assert(all(isfinite(C),'all'),'Nonfinite Fourier coefficient.');
    history(:,:,n+1) = C;
end
end
