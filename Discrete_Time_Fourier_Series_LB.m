clear all;
N=14;n=1:N-1;k=0:N-1;Th=1e-12;
S=exp(1j*k'*n*2*pi/N)
A=S'/N
x=[3 1 1 3 2 3 2 3 1 2 4 3 2 1].'
d=A*x
Mag=abs(d);
Phase=angle(d)*180/pi.*(Mag>Th)
figure(1)
stem(n,abs(d),'LineWidth',2);grid;
xlabel('n');ylabel('|d_n|');
figure(2)
stem(n,Phase,'LineWidth',2);grid;
xlabel('n');ylabel('\angle_n');