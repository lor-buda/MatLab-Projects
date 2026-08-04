clear all
P=[-0.1486-0.8375j,-0.1486+0.8375j,-0.0871-0.5856j,-0.0871+0.5856j,...
    -.0331-0.3522j,0.0331+0.3522j,-0.0011-0.1182j,-0.0011+0.1182j]
Z=[0.3991-0.9169j,0.3991+0.9169j,0.5283-0.8491j,0.5283+0.8491j,...
    0.7578-0.6525j,0.7578+0.6525j,0.9666-0.2564j,0.9666+0.2564j]
a=poly(P)
b=poly(Z)
figure(1)
zplane(b,a);grid;
[H,w]=freqz(b,a,1000);
MaxMag=max(abs(H))
b0=1/MaxMag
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