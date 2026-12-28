function [B,D,D2] = e2_basis(x,K)
 
x = x(:);
B = ones(numel(x),2*K+1);
D = zeros(size(B));
D2 = D;
for k = 1:K
    B(:,2*k) = sqrt(2)*cos(k*x);
    B(:,2*k+1) = sqrt(2)*sin(k*x);
    D(:,2*k) = -k*B(:,2*k+1);
    D(:,2*k+1) = k*B(:,2*k);
    D2(:,2*k:2*k+1) = -k^2*B(:,2*k:2*k+1);
end
end
