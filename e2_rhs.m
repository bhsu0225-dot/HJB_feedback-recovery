function H = e2_rhs(C,D,D2,beta,nu,rho)
 
p = D*C;
q = D2*C;
c = rho + 0.5*nu.*q;
H = 0.5*beta.*q + c - sqrt(p.^2 + c.^2);
end
