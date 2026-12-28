function [V,U,v] = e2_policy(C,X)
 
[~,nu,rho] = e2_model(size(X,2));
[v,p,q] = e2_evaluate(C,X);
V = mean(v,2);
U = atan2(-p,rho + 0.5*nu.*q);
end
