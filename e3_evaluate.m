function [V,U,p,r,minimum] = e3_evaluate(C,X)
 
[kappa,w,tilt] = e3_model();
classes = mod(0:size(X,2)-1,numel(tilt))+1;
coef = C(:,classes);
K = (size(C,1)-1)/2;
value = ones(size(X,1),1)*coef(1,:);
p = zeros(size(X));
r = zeros(size(X));
for k = 1:K
    c = cos(k*X);
    s = sin(k*X);
    wave = sqrt(2)*(c.*coef(2*k,:)+s.*coef(2*k+1,:));
    value = value + wave;
    p = p + sqrt(2)*k*(-s.*coef(2*k,:)+c.*coef(2*k+1,:));
    r = r - k^2*wave;
end

 
V = mean(value,2);
q = 0.5*r.*kappa-2*w;
[minimum,U] = e3_minimum(q,p+tilt(classes),w,1.6);
end
