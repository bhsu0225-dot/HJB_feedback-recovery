function [beta,nu,rho,c1,c2,c3,x0] = e2_model(d)
 
assert(d == 1000);
i = 0:d-1;
a = floor(i/100);
b = mod(floor(i/10),10);
c = mod(i,10);

beta = (20+a)/100;
nu   = 0.06*ones(1,d);
rho  = (80+b)/100;

 
c1 = (50+c)/100;
c2 =  0.2*ones(1,d);
c3 = -0.1*ones(1,d);
x0 =  0.4*ones(1,d);
end
