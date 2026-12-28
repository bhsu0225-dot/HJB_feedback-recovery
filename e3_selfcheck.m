function largestGap = e3_selfcheck()
 
index = (1:200)';
q = [-2;0;-1.5;2;-1.5-1e-12;-8;-8;0;-2;-2;8*sin(index)];
l = [0;0;1;2;1;1;-1;1e-9;1e-20;-1e-20;5*cos(sqrt(2)*index)];
w = [ones(10,1);0.4+0.55*(1+cos(sqrt(3)*index))];
[f,u,residual] = e3_minimum(q,l,w,1.6);
reference = zeros(size(q));
for j = 1:numel(q)
    r = roots([4*w(j),0,2*q(j),l(j)]);
    r = real(r(abs(imag(r))<1e-6));
    r = r(abs(r)<=1.6);
    candidates = [-1.6;1.6;r];
    v = w(j)*candidates.^4+q(j)*candidates.^2+l(j)*candidates+w(j);
    reference(j) = min(v);
end
largestGap = max(abs(f-reference));
assert(largestGap<1e-11 && residual<1e-9 && all(abs(u)<=1.6));
assert(u(1)==-1 && u(2)==0 && u(6)==-1.6 && u(7)==1.6);
assert(abs(u(8)+(1e-9/4)^(1/3))<1e-14 && u(9)<0 && u(10)>0);
end
