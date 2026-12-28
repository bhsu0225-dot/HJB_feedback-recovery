function [C,beta,nu,rho] = e2_initial(K,d)
 
assert(K >= 3 && K == floor(K));
[beta,nu,rho,c1,c2,c3] = e2_model(d);
C = zeros(2*K+1,d);
C(2,:) = c1/sqrt(2);
C(5,:) = c2/sqrt(2);
C(6,:) = c3/sqrt(2);
end
