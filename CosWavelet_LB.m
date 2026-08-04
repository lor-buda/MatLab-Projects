%Continuous Haar Wavelet Example (Triangle)
%Dr. James S. Kang, Professor, ECE Department, Cal Poly Pomona.
%ECE 307 HW 1.1
clear all;close all;
format compact;
syms t
phi0=heaviside(t)-heaviside(t-1);
phi1=heaviside(t)-2*heaviside(t-1/2)+heaviside(t-1);
phi2=sqrt(2)*heaviside(t)-2*sqrt(2)*heaviside(t-1/4)+sqrt(2)*heaviside(t-1/2);
phi3=sqrt(2)*heaviside(t-1)+sqrt(2)*heaviside(t-1/2)-2*sqrt(2)*heaviside(t-3/4);
phi4=2*heaviside(t)-4*heaviside(t-1/8)+2*heaviside(t-1/4);
phi5=2*heaviside(t-1/4)-4*heaviside(t-3/8)+2*heaviside(t-1/2);
phi6=2*heaviside(t-1/2)-4*heaviside(t-5/8)+2*heaviside(t-3/4);
phi7=2*heaviside(t-3/4)-4*heaviside(t-7/8)+2*heaviside(t-1);
f=cos(pi*t)*(heaviside(t)-heaviside(t-1));
Ef=int(f^2,0,1)
mu0=int(phi0^2,0,1)
mu1=int(phi1^2,0,1)
mu2=int(phi2^2,0,1)
mu3=int(phi3^2,0,1)
mu4=int(phi4^2,0,1)
mu5=int(phi5^2,0,1)
mu6=int(phi6^2,0,1)
mu7=int(phi7^2,0,1)
a0=int(phi0*f,t,0,1)
a1=int(phi1*f,t,0,1)
a2=int(phi2*f,t,0,1)
a3=int(phi3*f,t,0,1)
a4=int(phi4*f,t,0,1)
a5=int(phi5*f,t,0,1)
a6=int(phi6*f,t,0,1)
a7=int(phi7*f,t,0,1)
fa=a0*phi0+a1*phi1+a2*phi2+a3*phi3+a4*phi4+a5*phi5+a6*phi6+a7*phi7;
Efa=int(fa^2,0,1)
e=f-fa;
Ee=int(e^2,t,0,1)
Eea=Ef-Efa
a0=double(a0)
a1=double(a1)
a2=double(a2)
a3=double(a3)
a4=double(a4)
a5=double(a5)
a6=double(a6)
a7=double(a7)
Ef=double(Ef)
Efa=double(Efa)
Ee=double(Ee)
%plots
ta=0:0.001+eps:1.2;
phi0t=subs(phi0,t,ta);
phi1t=subs(phi1,t,ta);
phi2t=subs(phi2,t,ta);
phi3t=subs(phi3,t,ta);
phi4t=subs(phi4,t,ta);
phi5t=subs(phi5,t,ta);
phi6t=subs(phi6,t,ta);
phi7t=subs(phi7,t,ta);
ft=subs(f,t,ta);
fat=subs(fa,t,ta);
et=subs(e,t,ta);
figure(1)
plot(ta,phi0t,'LineWidth',2);grid on;axis([0,1.2,0,1.2]);
xlabel('t');ylabel('phi0(t)');title('Scaling Function');
figure(2)
plot(ta,phi1t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi1(t)');title('Wavelet Function');
figure(3)
plot(ta,phi2t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi2(t)');title('Wavelet Function');
figure(4)
plot(ta,phi3t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi3(t)');title('Wavelet Function');
figure(5)
plot(ta,phi4t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi4(t)');title('Wavelet Function');
figure(6)
plot(ta,phi5t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi5(t)');title('Wavelet Function');
figure(7)
plot(ta,phi6t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi6(t)');title('Wavelet Function');
figure(8)
plot(ta,phi7t,'LineWidth',2);grid on;axis([0,1.2,-1.2,1.2]);
xlabel('t');ylabel('phi7(t)');title('Wavelet Function');
figure(9)
plot(ta,ft,'LineWidth',2);hold on;plot(ta,fat,'--r','LineWidth',2);
grid on;%axis([0,1,-2.2,2.2]);
xlabel('t');ylabel('f(t) and fa(t)');
title('Original Function and Approximation');hold off
figure(10)
plot(ta,et,'LineWidth',2);grid on;%axis([0,1,-2.2,2.2]);
xlabel('t');ylabel('e(t)');title('Error Signal');