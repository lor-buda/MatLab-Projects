% Dr. James Kang, Professor, ECE Department, Cal Poly Pomona
% Exercise 18.9c, Modified, Two-sided, RC Circuit
%collum 11 is the center, the zero point
clear all;format long;
A=1;T0=1e-3;tau=0.42e-3;N=10;Th=1e-12;M1=2;M2=1000;td=0.28e-3;
% A=1;T0=1e-3;tau=0.25e-3;N=10;Th=1e-10;M1=2;M2=1000;td=0.125e-3;
R=158;C=0.087e-6;L=58e-3;
f0=1/T0
w0=2*pi/T0
d=tau/T0
a0=A*tau/T0
% a0=0
% a0=A/2  %triangular, sawtooth
n=-N:N;
f2=n*f0;
F=A*d*sinc(n*d).*exp(-1j*n*w0*td) %rectangular
% F=A*d*sinc(n*d).^2.*exp(-1j*n*w0*td) %triangular
% F=1j*A./(2*pi*n).*exp(-1j*n*w0*td) %sawtooth
%F(N+1)=a0 %triangular, sawtooth
Fmag=abs(F)
Fmag(N+1)=a0;
Fphase=angle(F).*(abs(F)>Th)
Fphased=Fphase*180/pi
%
% H=(1/(R*C))./(1j*n*w0+(1/(R*C)))    %RC LPF
% H=(1j*n*w0)./(1j*n*w0+(1/(R*C)))    %CR HPF
 H=((R/L)*1j*n*w0)./((1j*n*w0).^2+(R/L)*1j*n*w0+(1/(L*C))) %LCR BPF
% H=(1/(L*C))./((1j*n*w0).^2+(R/L)*1j*n*w0+(1/(L*C))) %RLC LPF
% H=((1j*n*w0).^2)/((1j*n*w0).^2+(R/L)*1j*n*w0+(1/(L*C))) %RCL HPF
Hmag=abs(H)

Hphase=angle(H)  
Hphased=Hphase*180/pi
%
Y=F.*H                      
Ymag=abs(Y)                 
YPhase=Fphase+Hphase
Yphase=YPhase.*(abs(Y)>Th)
Yphased=Yphase*180/pi
%
t=-M1*T0:T0/M2:M1*T0;
f=F(N+1);
for i=1:N
    f=f+F(N+1+i)*exp(1j*2*pi*(i)*t/T0)+F(N+1-i)*exp(1j*2*pi*(-i)*t/T0);
end
y=Y(N+1);
for i=1:N
    y=y+Y(N+1+i)*exp(2j*pi*(i)*t/T0)+Y(N+1-i)*exp(2j*pi*(-i)*t/T0);
end
f0a=0.5*(1+square(2*pi*(t-td+tau/2)/T0,100*tau/T0)); %rectangular
figure(1)
stem(f2,Fmag,'LineWidth',2);grid;
xlabel('f (kHz)');ylabel('|F_n|');
set(gca,'XTick',-N*f0:f0:N*f0)
set(gca,'XTickLabel',-N:N)
set(gca,'YTick',0:0.1:0.5)
set(gca,'YTickLabel',0:0.1:0.5)
axis([-N*f0,N*f0,0,0.5]);
%
% f0a=0.5*(1+sawtooth(2*pi*(t-td+T0/2)/T0,0.5)); %triangular
% f0a=0.5*(1+square(2*pi*(t+0*T0)/T0,25)); %rectangular, td=0.125e-3
% f0a=0.5*(1+sawtooth(2*pi*(t-td+T0/2)/T0,0.5)); %triangular
% f0a=0.5*(1+sawtooth(2*pi*(t+0*T0)/T0,1)); %Sawtooth
%
figure(2)
stem(f2,Fphased,'LineWidth',2);grid;
xlabel('f (kHz)');ylabel('\angleF_n (deg)');
set(gca,'XTick',-N*f0:f0:N*f0)
set(gca,'XTickLabel',-N:N)
set(gca,'YTick',-180:90:180)
set(gca,'YTickLabel',-180:90:180)
axis([-N*f0,N*f0,-180,180]);
figure(3)
stem(f2,Hmag,'LineWidth',2);grid;
xlabel('f (kHz)');ylabel('|H_n|');
set(gca,'XTick',-N*f0:f0:N*f0)
set(gca,'XTickLabel',-N:N)
set(gca,'YTick',0:0.2:1)
set(gca,'YTickLabel',0:0.2:1)
axis([-N*f0,N*f0,0,1]);
figure(4)
stem(f2,Hphased,'LineWidth',2);grid;
xlabel('f (kHz)');ylabel('\angleH_n (deg)');
set(gca,'XTick',-N*f0:f0:N*f0)
set(gca,'XTickLabel',-N:N)
set(gca,'YTick',-90:45:90)
set(gca,'YTickLabel',-90:45:90)
axis([-N*f0,N*f0,-90,90]);
figure(5)
stem(f2,Ymag,'LineWidth',2);grid;
xlabel('f (kHz)');ylabel('|Y_n|');
set(gca,'XTick',-N*f0:f0:N*f0)
set(gca,'XTickLabel',-N:N)
set(gca,'YTick',0:0.1:0.5)
set(gca,'YTickLabel',0:0.1:0.5)
axis([-N*f0,N*f0,0,0.5]);
figure(6)
stem(f2,Yphased,'LineWidth',2);grid;
xlabel('f (kHz)');ylabel('\angleY_n (deg)');
set(gca,'XTick',-N*f0:f0:N*f0)
set(gca,'XTickLabel',-N:N)
set(gca,'YTick',-270:90:270)
set(gca,'YTickLabel',-270:90:270)
axis([-N*f0,N*f0,-270,270]);
figure(7)
plot(t,f,'LineWidth',2);grid;hold on;
plot(t,f0a,'r-');xlabel('t');ylabel('f^\wedge(t)');hold off;
title(['Approximation of f(t) with DC + up to ',num2str(N),'th Harmonic']);
axis([-M1*T0,M1*T0,-0.2*A,1.2*A]);
figure(8)
plot(t,y,'LineWidth',2);grid;hold on;
plot(t,f0a,'r-');xlabel('t');ylabel('y^\wedge(t)');hold off;
title(['Approximation of y(t) with DC + up to ',num2str(N),'th Harmonic']);
axis([-M1*T0,M1*T0,-0.2*A,1.2*A]);
% axis([-M1*T0,M1*T0,-1.2*A,1.2*A]); %HPF