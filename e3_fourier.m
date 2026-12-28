function [F,D,D2] = e3_fourier(x,K)
 
x = x(:);
z = x*(1:K);
c = sqrt(2)*cos(z);
s = sqrt(2)*sin(z);
F = ones(numel(x),2*K+1);
D = zeros(size(F));
D2 = D;
F(:,2:2:end) = c;
F(:,3:2:end) = s;
D(:,2:2:end) = -s.*(1:K);
D(:,3:2:end) = c.*(1:K);
D2(:,2:2:end) = -c.*(1:K).^2;
D2(:,3:2:end) = -s.*(1:K).^2;
end
