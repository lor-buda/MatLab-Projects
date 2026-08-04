clear all;
syms z v k
v = 1/z;
H=(1-1.2*v+0.32*v^2)/(1-1.8*v+0.99*v^2-0.162*v^3)
h=iztrans (H,k)
ha=vpa(h,5)
ka=0:20;
ha=subs(h,k,ka);
stem(ka,ha);
grid;
xlabel('k');ylabel('h(k)');
title('Impulse Response')