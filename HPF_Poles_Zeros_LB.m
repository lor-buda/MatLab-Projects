clear all
P=[0,0,0,0,0,0,0,0,0,0,0,0];
Z=[-4.0559+0.0000j,-3.1542+0.0000j,0.7795+0.9728j,0.7795-0.9728j,0.9645+0.2641j,...
    0.9645-0.2641j,0.5420+0.8404j,0.5420-0.8404j,0.5016+0.6260j,0.5016-0.6260j,...
    -0.3170+0.0000j,-0.2466+0.0000j];
a=poly(P)
b=poly(Z)
figure(1)
zplane(b,a);grid;
k=0:12;
b0=sum(a.*(-1).^k)/sum(b.*(-1).^k)
[H,w]=freqz(b0*b,a,1000);
figure(2)
plot(w/pi,abs(H),'LineWidth',2);grid;
xlabel('\theta/\pi');
ylabel('|H(\theta)|');
figure(3)
plot(w/pi,20*log10(abs(H)),'LineWidth',2);grid;
xlabel('\theta/\pi');
ylabel('|H(\theta)| (dB)');
figure(4)
plot(w/pi,angle(H)*180/pi,'LineWidth',2);grid;
xlabel('\theta/\pi');
ylabel('\angleH(\theta) (deg)');