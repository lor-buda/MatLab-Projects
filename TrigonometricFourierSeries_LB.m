% Dr. James Kang, Professor, ECE Department, Cal Poly Pomona
% General Case, RC circuit
clc, clear, clear all;
%c = cn, theta = rad, thetad = deg, everything starts at n =0
% f(t) = c*cos(2pinf+thetad);
% if td not = 0, f(t) = gc*cos(2pinf+gthetad);
% td will cause a change on the phase angle
clear all;format short;format compact;
A=1;T0=1e-3;tau=0.32e-3;N=10;td=0.21e-3;
% A=1;T0=1e-3;tau=0.25e-3;N=10;td=0.0e-3;
% A=1;T0=1e-3;tau=0.25e-3;N=10;td=0.5e-3;
% A=1;T0=1e-3;tau=0.25e-3;N=10;td=-0.25e-3;
% A=1;T0=1e-3;tau=0.25e-3;N=10;td=0.125e-3;
 R=900;C=0;M1=2;M2=1000;Th=1e-10;M=N;L=72e-3;
% R=900;C=0.1e-6;M1=2;M2=1000;Th=1e-10;M=N;
f0=1/T0
w0=2*pi/T0
d=tau/T0 %rectangular
a0=A*tau/T0 %rectangular
% a0=A/2 %triangular, sawtooth
% a0=0 %average of f(t) = 0
n1=1:N;
n=0:N;
f1=f0*n;
aa=2*A*d*sinc(n1*d); %rectangular
% aa=A*sinc(n1/2).^2; %triangular
% aa=zeros(1,N); %sawtooth
a=[a0,aa]
ba=zeros(1,N); %rectangular, triangular
% ba=-A./(pi*n1); %sawtooth
b=[0,ba]
c=sqrt(a.^2+b.^2)
theta=zeros(1,N+1);
for i=1:length(a)
if (abs(a(i))<=Th)&&(abs(b(i))<=Th)
theta(i)=0;
elseif (a(i)<-Th)&&(abs(b(i))<=Th)
theta(i)=pi;
elseif (a(i)>Th)&&(abs(b(i))<=Th)
theta(i)=0;
elseif (abs(a(i))<Th)&&(b(i)>Th)
theta(i)=-pi/2;
elseif (abs(a(i))<Th)&&(b(i)<-Th)
theta(i)=pi/2;
else
theta(i)=-atan2(b(i),a(i));
end
end
theta
theta=wrapToPi(theta)
thetad=theta*180/pi
ga0=a0;
gaa=aa.*cos(n1*w0*td)-ba.*sin(n1*w0*td);
gba=aa.*sin(n1*w0*td)+ba.*cos(n1*w0*td);
ga=[ga0,gaa]
gb=[0,gba]
gc=sqrt(ga.^2+gb.^2)
gtheta=(theta-n*w0*td).*(gc>=Th)
gtheta=wrapToPi(gtheta)
gthetad=gtheta*180/pi
%
% H=(1/(R*C))./(1j*n*w0+(1/(R*C))) %TF (one-sided) H(nw0) RC LPF
% H=(R/L)./(1j*n*w0+R/L) %TF LR
% H=(1j*n*w0)./(1j*n*w0+(1/(R*C))) %CR HPF
 H=(1j*n*w0)./(1j*n*w0+(R/L)) %HPF RL
% H=((R/L)*1j*n*w0)./((1j*n*w0).^2+(R/L)*1j*n*w0+(1/(L*C))) %LCR BPF
% H=(1/(L*C))./((1j*n*w0).^2+(R/L)*1j*n*w0+(1/(L*C))) %RLC LPF
% H=((1j*n*w0).^2)/((1j*n*w0).^2+(R/L)*1j*n*w0+(1/(L*C))) %RCL HPF
Hmag=abs(H)             %abs(H(nwo))
Hphase=angle(H)         %angle(H(nw0))
Hphased=Hphase*180/pi   %angle(H(nw0)) in degrees
yc=gc.*Hmag             %Trig coeffs yc(n) of the output y(t)
yp=(gtheta+Hphase).*(yc>=Th) %phase ytheta(n) of y(t)
ypd=yp*180/pi %phase ytheta(n) in degrees
%Plots for f(t)
figure(1)
stem(f1,c,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('fc_n');
set(gca,'YTick',0:0.1:0.7)
set(gca,'YTickLabel',0:0.1:0.7)
axis([0,N*f0,0,0.7])
figure(2)
stem(f1,thetad,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('\theta_n (deg)');
set(gca,'YTick',-180:90:180)
set(gca,'YTickLabel',-180:90:180)
t1=-2*T0:T0/M2:2*T0;
%
f0a=0.5*(1+square(2*pi*(t1+tau/2)/T0,100*d)); %rectangular
% f0a=0.5*(1+sawtooth(2*pi*(t1+T0/2)/T0,0.5)); %triangular
% f0a=0.5*(1+sawtooth(2*pi*(t1+0*T0)/T0,1)); %Sawtooth
% g0=A*0.5*(1+square(2*pi*(t1-td+d/2*T0)/T0,100*d)); %rectangular
% g0=0.5*(1+square(2*pi*(t1+0*T0)/T0,100*d)); %rectangular
% g0=0.5*(1+sawtooth(2*pi*(t1-td+T0/2)/T0,0.5)); %triangular
%
M=10;
f2=a(1);
for i=2:M+1
f2=f2+a(i)*cos(2*pi*(i-1)*t1/T0)+b(i)*sin(2*pi*(i-1)*t1/T0);
end
figure(3)
plot(t1,f2,'LineWidth',2);grid;hold on;
plot(t1,f0a,'r-');xlabel('t');ylabel('f^\wedge(t)');hold off;
axis([-2*T0,2*T0,-0.2*A,1.2*A]);
title(['Approximation of f(t) with DC + up to ',num2str(M),'th Harmonic']);
%Plots for g(t)
figure(4)
stem(f1,gc,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('gc_n');
set(gca,'YTick',0:0.1:0.7)
set(gca,'YTickLabel',0:0.1:0.7)
axis([0,N*f0,0,0.7])
figure(5)
stem(f1,gthetad,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('g\theta_n (deg)');
set(gca,'YTick',-180:45:0)
set(gca,'YTickLabel',-180:45:0)
%
g0=0.5*(1+square(2*pi*(t1-td+tau/2)/T0,100*d));
% g0=0.5*(1+square(2*pi*(t1+0*T0)/T0,100*d));
M=10;
g2=ga(1);
for i=2:M+1
g2=g2+ga(i)*cos(2*pi*(i-1)*t1/T0)+gb(i)*sin(2*pi*(i-1)*t1/T0);
end
y=yc(1);
for i=2:M+1
y=y+yc(i)*cos(2*pi*(i-1)*(t1)/T0+yp(i));
end
figure(6)
plot(t1,g2,'LineWidth',2);grid;hold on;
plot(t1,g0,'r-');xlabel('t');ylabel('g^\wedge(t)');hold off;
axis([-2*T0,2*T0,-0.2*A,1.2*A]);
title(['Approximation of g(t) with DC + up to ',num2str(M),'th Harmonic']);
%Plots of magnitude and phase of H(nw0)
figure(7)
stem(f1,Hmag,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('|H(n\omega_0)|');
set(gca,'YTick',0:0.2:1)
set(gca,'YTickLabel',0:0.2:1)
figure(8)
stem(f1,Hphased,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('\angleH(n\omega_0)(deg)');
set(gca,'YTick',-90:45:0)
set(gca,'YTickLabel',-90:45:0)
axis([0,N*f0,-90,0])
%Plots of y(t)
figure(9)
stem(f1,yc,'LineWidth',2);grid;xlabel('f (Hz)');ylabel('yc_n');
set(gca,'YTick',-0.4:0.2:0.8)
set(gca,'YTickLabel',-0.4:0.2:0.8)
figure(10)
stem(f1,ypd,'LineWidth',2);grid;
xlabel('f (Hz)');ylabel('y\theta_n (deg)');
set(gca,'YTick',-180:45:180)
set(gca,'YTickLabel',-180:45:180)
axis([0,N*f0,-180,180])
figure(11)
plot(t1,y,'LineWidth',2);grid;
hold on;
plot(t1,g0,'r-');xlabel('t');ylabel('y^\wedge(t)');
hold off;
title(['Approx of y(t) with dc + up to ',num2str(M),'th Harmonic']);
set(gca,'XTick',-M1*T0:T0/2:M1*T0)
set(gca,'XTickLabel',-M1*T0:T0/2:M1*T0)
set(gca,'YTick',-0.2*A:0.2*A:1.2*A)
set(gca,'YTickLabel',-0.2*A:0.2*A:1.2*A)
axis([-M1*T0,M1*T0,-0.2*A,1.2*A]);
% axis([-M1*T0,M1*T0,-0.2*A,1.2*A]);
%
