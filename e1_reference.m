function [P,p,c] = e1_reference(tau,tol)
[d,T,~,~,S,s,g0,A,G,a,C,Q,q] = e1_data();
rhs = @(~,y) odeDerivative(y,A,G,a,C,Q,q);
options = odeset('RelTol',tol,'AbsTol',0.01*tol);
solution = ode113(rhs,[0 T],[S(:);s;g0],options);
y = deval(solution,tau);

P = reshape(y(1:d*d,:),d,d,[]);
p = y(d*d+(1:d),:);
c = y(end,:);
end

function dy = odeDerivative(y,A,G,a,C,Q,q)
d = size(A,1);
P = reshape(y(1:d*d),d,d);
p = y(d*d+(1:d));
[dP,dp,dc] = e1_rhs(P,p,A,G,a,C,Q,q);
dy = [dP(:);dp;dc];
end
