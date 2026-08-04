clear all;
syms z v k
v = 1/z
Y = (0.4*v+0.16*v^2)/((1-1.3*v+0.4*v^2)*(1-0.4*v)^3) + (4.7-1.2*v)/(1-1.3*v+0.4*v^2)
y = iztrans(Y,k)
yc = vpa(y,6)