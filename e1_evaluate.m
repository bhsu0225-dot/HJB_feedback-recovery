function [value,policy] = e1_evaluate(X,P,p,c,B,R)
value = 0.5*sum((X*P).*X,2) + X*p + c;
policy = -((X*P+p')*B)/R;
end
