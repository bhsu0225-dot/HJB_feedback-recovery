function [P,p,c] = e1_advance(N)
% Starting from the terminal value, perform N steps of explicit Euler integration
%  in reverse time tau = T-t.
[d,T,~,~,S,s,g0,A,G,a,C,Q,q] = e1_data();
h = T/N;

% The k-th layer corresponds to tau = (k-1)h,
%  and the last layer corresponds to physical time t = 0.
P = zeros(d,d,N+1);
p = zeros(d,N+1);
c = zeros(1,N+1);
P(:,:,1) = S;
p(:,1) = s;
c(1) = g0;

for k = 1:N
    [dP,dp,dc] = e1_rhs(P(:,:,k),p(:,k),A,G,a,C,Q,q);
    nextP = P(:,:,k) + h*dP;
    P(:,:,k+1) = (nextP + nextP')/2;
    p(:,k+1) = p(:,k) + h*dp;
    c(k+1) = c(k) + h*dc;
end
end
