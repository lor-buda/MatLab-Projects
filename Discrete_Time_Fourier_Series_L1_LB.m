clear all;
L1=3;N=10;n=1:N-1;Th=1e-12;
d=(1/N)*[2*L1+1,sin(n*pi*(2*L1+1)/N)./sin(n*pi/N)]
n=0:N-1;
Mag=abs(d);
Phase=angle(d)*180/pi.*(Mag>Th)
figure(1)
stem(n,abs(d),'LineWidth',2);grid;
xlabel('n');ylabel('|d_n|');
figure(2)
stem(n,Phase,'LineWidth',2);grid;
xlabel('n');ylabel('\angle_n');