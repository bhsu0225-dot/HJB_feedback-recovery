function [dP,dp,dc] = e1_rhs(P,p,A,G,a,C,Q,q)

dP = A'*P + P*A - P*G*P + Q;
dp = (A'-P*G)*p + P*a + q;
dc = a'*p + 0.5*sum(C.*P,'all') - 0.5*p'*G*p;
end
