function [C,history] = e2_solve(K,N,Q,T,d)
 
[C,beta,nu,rho] = e2_initial(K,d);
x = -pi + 2*pi*((0:Q-1)' + 0.5)/Q;
[B,D,D2] = e2_basis(x,K);
h = T/N;

if nargout > 1
    history = zeros(2*K+1,d,N+1);
    history(:,:,1) = C;
end

 
for n = 1:N
    F1 = (B' * e2_rhs(C,D,D2,beta,nu,rho))/Q;
    C1 = C + h*F1;
    F2 = (B' * e2_rhs(C1,D,D2,beta,nu,rho))/Q;
    C2 = 0.75*C + 0.25*(C1 + h*F2);
    F3 = (B' * e2_rhs(C2,D,D2,beta,nu,rho))/Q;
    C = C/3 + (2/3)*(C2 + h*F3);
    assert(all(isfinite(C),'all'),'Nonfinite Fourier coefficient.');
    if nargout > 1
        history(:,:,n+1) = C;
    end
end
end
