clear all;
syms z v k
v = 1/z;
Hs=(1-1.2*v+0.32*v^2)/((1-1.8*v+0.99*v^2-0.162*v^3)*(1-v))
hs=iztrans (Hs,k)
hsa=vpa(hs,5)
ka=0:50;
hsa=subs(hs,k,ka);
stem(ka,hsa);
grid;
xlabel('k');ylabel('y_s(k)');
title('Step Response')