%% Now we are solving ODE for finding moles for each component %%
clc
clear all
T=[0 2]; % Study for 0 to 2 seconds
Na=6.022*10^17; % Na = Avogadro's constant in m^3
pch4=0.45*101325; % pch4 = partial pressure of CH4 in pascal
par=0.45*101325; % par = partial pressure of Ar in pascal 
pzncl2=0.1*101325; % pzncl2 = partial pressure of ZnCl2 in pascal
v0=0.001; % vi = Volume of reactor at initial in m^3
n1=pch4*v0/(8.314*1273); % moles of CH4
n4=pzncl2*v0/(8.314*1273); % moles of Zn(Cl)2
nar=par*v0/(8.314*1273); % moles of Zn(Cl)2
n0=n1+n4+nar; % initial moles
m=[n1 0 0 n4 0 0 0 0 0 0 0 0 0 0 0]; % Initial condition for ODE
[T,mol] = ode15s(@bmrates,T,m) % By this we get mol matrix at different t 
narr=repmat(nar,27,1); % Converting scalar nar to column matrix narr
nt = sum(mol,2) + narr;
for i=1:length(T)
   v(i)=(v0*nt(i))/n0;
end
v=v';

%% Plot of variation of concentration of CH4 w.r.t time %%

figure
plot(T,mol(:,1)./v,'-')
title('Variation in concentration of CH_{4}','Interpreter','tex');
legend('CH_{4}','Interpreter','tex')
xlabel('Time (sec)',"FontWeight","bold");
ylabel('Concentration (mol/m^{3})',"FontWeight","bold",'Interpreter','tex');

%% Plot of variation of concentration of ZnCl2 w.r.t time %%

figure
plot(T,mol(:,4)./v,'-',"Color","red")
title('Variation in concentration of ZnCl_{2}','Interpreter','tex');
legend('ZnCl_{2}',"FontWeight","bold",'Interpreter','tex')
xlabel('Time (sec)',"FontWeight","bold");
ylabel('Concentration (mol/m^{3})',"FontWeight","bold",'Interpreter','tex');

%% Plot of variation of product concentration %%

figure
plot(T,mol(:,7)./v,"red")
hold on
plot(T,mol(:,8)./v,"blue")
plot(T,mol(:,9)./v,"black")
plot(T,mol(:,11)./v,"green")
title('Variation in concentration of products');
legend('CH_{3}ZnCl','HCl','H_{2}','C_{2}H_{6}','Interpreter','tex')
xlabel('Time (sec)',"FontWeight","bold");
ylabel('Concentration (mol/m^{3})',"FontWeight","bold",'Interpreter','tex');
hold off

%% Adding perturbation in rate constants %%

kfwd=[1.5*10^-3  9.8*10^-4  Na*4.0*10^-20  Na*4.2*10^-13  Na*6.4*10^-18  Na*3.0*10^-11  Na*9.5*10^-23  Na*7.5*10^-17  Na*1.1*10^-19  Na*2.3*10^-20  Na*9.3*10^-12  Na*4.2*10^-19  Na*3.9*10^-14  Na*5.7*10^-11  Na*2.2*10^-10  Na*4.5*10^-10  Na*6.5*10^-10  Na*2.1*10^-10  Na*7.8*10^-11  Na*2.8*10^-11  Na*2.0*10^-10  Na*3.8*10^-11];

kbwd=[Na*1.1*10^-9  Na*5*10^-11  Na*5.2*10^-15  Na*2.6*10^-14  Na*3.6*10^-14  Na*6.1*10^-13  Na*3.2*10^-17  Na*2.9*10^-13  Na*3.5*10^-13  Na*4.4*10^-14  Na*3.9*10^-13  Na*2.4*10^-14  Na*1.2*10^-17  Na*5.0*10^-13  Na*2.5*10^-14  1.4*10^-4  1.4*10^-4  12  9.5*10^3  3.0*10^-5  80  1.5*10^3];

% Perturbing rate constants to by 10%
keq=kfwd./kbwd;
kfwdn=1.10*kfwd;
kbwdn=kfwdn./keq;

%% Degree of rate control for reactions which have CH4 %%

% p1 is rate of CH4
% P1 = v*(r1+r3+r4+r5+r6+r7+r8+r9+r10)
p1=v.*((-kfwd(1)*(mol(:,1)./v) + kbwd(1)*(mol(:,2)./v).*(mol(:,3)./v)) + (-kfwd(3)*(mol(:,4)./v).*(mol(:,1)./v) + kbwd(3)*(mol(:,7)./v).*(mol(:,8)./v)) + (-kfwd(4)*(mol(:,1)./v).*(mol(:,3)./v) + kbwd(4)*(mol(:,2)./v).*(mol(:,9)./v)) + (-kfwd(5)*(mol(:,1)./v).*(mol(:,6)./v) + kbwd(5)*(mol(:,10)./v).*(mol(:,3)./v)) + (-kfwd(6)*(mol(:,1)./v).*(mol(:,6)./v) + kbwd(6)*(mol(:,2)./v).*(mol(:,8)./v)) + (-kfwd(7)*(mol(:,1)./v).*(mol(:,2)./v) + kbwd(7)*(mol(:,11)./v).*(mol(:,3)./v)) + (-kfwd(8)*(mol(:,5)./v).*(mol(:,1)./v) + kbwd(8)*(mol(:,12)./v).*(mol(:,2)./v)) + (-kfwd(9)*(mol(:,5)./v).*(mol(:,1)./v) + kbwd(9)*(mol(:,7)./v).*(mol(:,3)./v)) + (-kfwd(10)*(mol(:,5)./v).*(mol(:,1)./v) + kbwd(10)*(mol(:,13)./v).*(mol(:,8)./v)));

for i=1:length(T)
x1(i)=v(i).*(((kbwdn(1)*(mol(i,2)./v(i)).*(mol(i,3)./v(i))./p1(i)) - (kfwdn(1)*(mol(i,1)./v(i))./p1(i))));
x3(i)=v(i).*((kbwdn(3)*(mol(i,7)./v(i)).*(mol(i,8)./v(i))./p1(i)) - (kfwdn(3)*(mol(i,4)./v(i)).*(mol(i,1)./v(i))./p1(i)));
x4(i)=v(i).*((kbwdn(4)*(mol(i,2)./v(i)).*(mol(i,9)./v(i))./p1(i)) - (kfwdn(4)*(mol(i,1)./v(i)).*(mol(i,3)./v(i))./p1(i)));
x5(i)=v(i).*((kbwdn(5)*(mol(i,10)./v(i)).*(mol(i,3)./v(i))./p1(i)) - (kfwdn(5)*(mol(i,1)./v(i)).*(mol(i,6)./v(i))./p1(i)));
x6(i)=v(i).*((kbwdn(6)*(mol(i,2)./v(i)).*(mol(i,8)./v(i))./p1(i)) - (kfwdn(6)*(mol(i,1)./v(i)).*(mol(i,6)./v(i))./p1(i)));
x7(i)=v(i).*((kbwdn(7)*(mol(i,11)./v(i)).*(mol(i,3)./v(i))./p1(i)) - (kfwdn(7)*(mol(i,1)./v(i)).*(mol(i,2)./v(i))./p1(i)));
x8(i)=v(i).*((kbwdn(8)*(mol(i,12)./v(i)).*(mol(i,2)./v(i))./p1(i)) - (kfwdn(8)*(mol(i,5)./v(i)).*(mol(i,1)./v(i))./p1(i)));
x9(i)=v(i).*((kbwdn(9)*(mol(i,7)./v(i)).*(mol(i,3)./v(i))./p1(i)) - (kfwdn(9)*(mol(i,5)./v(i)).*(mol(i,1)./v(i))./p1(i)));
x10(i)=v(i).*((kbwdn(10)*(mol(i,13)./v(i)).*(mol(i,8)./v(i))./p1(i)) - (kfwdn(10)*(mol(i,5)./v(i)).*(mol(i,1)./v(i))./p1(i)));
end

% x2 and x11 to x22 is zero because these rates does not have CH4%

%% Plot of degree of rate control %%

figure
plot(T(1:15),x1(1:15),'DisplayName','x1','Color','blue')
hold on
plot(T(1:15),x3(1:15),'DisplayName','x3','Color','red')
plot(T(1:15),x4(1:15),'DisplayName','x4','Color','green')
plot(T(1:15),x5(1:15),'DisplayName','x5','Color','yellow')
plot(T(1:15),x6(1:15),'DisplayName','x6','Color','black')
plot(T(1:15),x7(1:15),'DisplayName','x7','Color','#7E2F8E')
plot(T(1:15),x8(1:15),'DisplayName','x8','Color','magenta')
plot(T(1:15),x9(1:15),'DisplayName','x9','Color','cyan')
plot(T(1:15),x10(1:15),'DisplayName','x10','Color','#800080')
title('Degree of rate control (xi) VS Time',"FontWeight","bold")
xlabel('Time (sec)',"FontWeight","bold")
ylabel('Degree of rate control (xi)',"FontWeight","bold")
legend('rxn 1','rxn 3','rxn 4','rxn 5','rxn 6','rxn 7','rxn 8','rxn 9','rxn 10')
xlim([0 0.08])
ylim([0,1])
hold off
