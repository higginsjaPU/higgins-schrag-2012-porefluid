%%%

z = linspace(0,270,28);

G0 = [10 4];                 % Site 984 = [37 10.5]
                             % Site 1082 = [? 11]  ~10cm/kyr avg. sed.
                             % Site 1086 = [7.5 4] ~ 5cm/kyr avg. sed.   
                             % Site 1219 = [? ?] < 1cm/kyr avg. sed.
                             % Site 1012   [10 4]  ~ 5cm/kyr
                             % Site 925   [7 1.5]   ~3-4 cm/kyr
[z,G]=ode45('ddz',z,G0);


vg = G(:,2)-G(:,1);

figure(2)
plot(G(:,1),z,'r')
hold on
plot(G(:,2),z,'k')
plot(vg,z,'bo')
set(gca,'YDir','reverse')





