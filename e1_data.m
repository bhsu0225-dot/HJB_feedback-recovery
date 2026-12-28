function [d,T,B,R,S,s,g0,A,G,a,C,Q,q] = e1_data()
d = 100;
T = 2;
D = diag(ones(d-1,1),1);
i = (1:d)';
v = sin(2*pi*i/d)/sqrt(d);
w = cos(pi*i/d)/sqrt(d);

A = -0.4*eye(d) + 0.1*(D-D');
B = eye(d) + 0.15*(D+D');
a = 0.1*v;
Sigma = 0.2*eye(d);
Q = 0.4*eye(d) + 0.02*(v*v');
R = eye(d);
q = 0.05*w;
G = B*(R\B');
C = Sigma*Sigma';

S = 0.8*eye(d) + 0.03*(w*w');
s = 0.08*v;
g0 = 0.3;
end
