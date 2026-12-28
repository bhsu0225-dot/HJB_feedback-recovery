function [minimum,control,residual] = e3_minimum(q,l,w,bound)
 
w = w+zeros(size(q));
l = l+zeros(size(q));
assert(bound>0 && all(w(:)>0) && all(isfinite(q(:))) && all(isfinite(l(:))));
y0 = sqrt(max(-q./(2*w),0));
a = abs(l);
interior = y0<bound & (4*w*bound^3+2*q*bound>a) & a>0;

 
y = bound+zeros(size(q));
for j = 1:6
    y2 = y.^2;
    F = (4*w.*y2+2*q).*y-a;
    slope = 12*w.*y2+2*q;
    candidate = y-F./max(slope,realmin);
    y = max(min(y0,bound),min(bound,candidate));
end
y(~interior) = bound;
tie = (a==0);
y(tie) = min(y0(tie),bound);

 
minSlope = 12*w.*y0.^2+2*q;
bad = interior & (minSlope<=0 | abs((4*w.*y.^2+2*q).*y-a)>1e-13*minSlope);
if any(bad(:))
    lo = y0(bad);
    hi = bound+zeros(size(lo));
    W = w(bad);
    Q = q(bad);
    A = a(bad);
    for j = 1:56
        mid = (lo+hi)/2;
        pos = (4*W.*mid.^2+2*Q).*mid>A;
        hi(pos) = mid(pos);
        lo(~pos) = mid(~pos);
    end
    y(bad) = (lo+hi)/2;
end
control = y;
control(l>=0) = -control(l>=0);
minimum = ((w.*y.^2+q).*y-a).*y+w;
if nargout>2
   
    derivative = 4*w.*control.^3+2*q.*control+l;
    left = control==-bound;
    right = control==bound;
    derivative(left) = min(0,derivative(left));
    derivative(right) = max(0,derivative(right));
    residual = max(abs(derivative),[],'all');
end
end
