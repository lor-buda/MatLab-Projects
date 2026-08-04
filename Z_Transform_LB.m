syms k a theta z
oldparam=sympref('HeavisideAtOrigin',1); %changes heaviside(0) to 1, instead of 0.5
%x = (0.7)^(k-5)*heaviside(k-4)
%x = cos(theta*k)*heaviside(k)
%x = sin(theta*k)*heaviside(k)
%x = (k*a^(k))*heaviside(k)
x = (k-2)*heaviside(k-4)
%x = (k^(2)-6*k+11)*(0.7)^(k-4)*heaviside(k-3)
%x = (k-4)*(0.8)^(k-3)*heaviside(k-2)
X = ztrans (x)
X = simplify (X)
X = vpa(X,8)