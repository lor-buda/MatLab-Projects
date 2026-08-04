clear all;
syms z v k
v = 1/z;
Hr=((1-1.2*v+0.32*v^2)*v)/((1-1.8*v+0.99*v^2-0.162*v^3)*(1-v)^2)
hr=iztrans (Hr,k)
hra=vpa(hr,5)
ka=0:20;
hra=subs(hr,k,ka);
stem(ka,hra);hold on;
stem(ka,35*ka/9,'r');hold off;
grid;
xlabel('k');ylabel('y_r(k)');
title('Ramp Response')