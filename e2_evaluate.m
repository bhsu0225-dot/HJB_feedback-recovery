function [v,p,q] = e2_evaluate(C,x)
 
assert(size(x,2)==size(C,2),'State and coefficient dimensions differ.');
K = (size(C,1)-1)/2;
v = repmat(C(1,:),size(x,1),1);
p = zeros(size(x));
q = p;
for k = 1:K
    cs = cos(k*x);
    sn = sin(k*x);
    term = sqrt(2)*(cs.*C(2*k,:)+sn.*C(2*k+1,:));
    v = v+term;
    p = p+sqrt(2)*k*(-sn.*C(2*k,:)+cs.*C(2*k+1,:));
    q = q-k^2*term;
end
end
