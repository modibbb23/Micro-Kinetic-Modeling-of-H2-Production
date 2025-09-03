%% First we define function
function dydt = bmrates(~,mol)
%%

% dydt = Rate of components
% mol = moles of components 

% Here we are defining rate of species and concentration
%p1 = d[CH4]/dt  &  mol(1) = [CH4]
%p2 = d[CH3]/dt  &  mol(2) = [CH3]
%p3 = d[H]/dt  &  mol(3) = [H]
%p4 = d[Zn(Cl)2]/dt  &  mol(4) = [Zn(Cl)2]
%p5 = d[ZnCl]/dt  &  mol(5) = [ZnCl]
%p6 = d[Cl]/dt  &  mol(6) = [Cl]
%p7 = d[CH3ZnCl]/dt  &  mol(7) = [CH3ZnCl]
%p8 = d[HCl]/dt  &  mol(8) = [HCl]
%p9 = d[H2]/dt  &  mol(9) = [H2]
%p10 = d[CH3Cl]/dt  &  mol(10) = [CH3Cl]
%p11 = d[C2H6]/dt  &  mol(11) = [C2H6]
%p12 = d[HZnCl]/dt  &  mol(12) = [HZnCl]
%p13 = d[ZnCH3]/dt  & mol(13) = [ZnCH3]
%p14 = d[CH2ZnCl]/dt  &  mol(14) = [CH2ZnCl]
%p15 = d[Cl2]/dt  &  mol(15) = [Cl2]

%% Given data & other requirements

Na=6.022*10^(17); % Na = Avogadro's constant in m^3
pch4=0.45*101325; % pch4 = partial pressure of CH4 in pascal
par=0.45*101325; % par = partial pressure of Ar in pascal 
pzncl2=0.1*101325; % pzncl2 = partial pressure of ZnCl2 in pascal
v0=0.001; % vi = Volume of reactor at initial in m^3
n1=pch4*v0/(8.314*1273); % moles of CH4
n4=pzncl2*v0/(8.314*1273); % moles of Zn(Cl)2
nar=par*v0/(8.314*1273); % moles of Zn(Cl)2
n0=n1+n4+nar; % initial moles
nt=mol(1)+mol(2)+mol(3)+mol(4)+mol(5)+mol(6)+mol(7)+mol(8)+mol(9)+mol(10)+mol(11)+mol(12)+mol(13)+mol(14)+mol(15)+nar;
v=(nt*v0)/n0;

%% Given Forward and Backward rate constant

kfwd=[1.5*10^-3  9.8*10^-4  Na*4.0*10^-20  Na*4.2*10^-13  Na*6.4*10^-18  Na*3.0*10^-11  Na*9.5*10^-23  Na*7.5*10^-17  Na*1.1*10^-19  Na*2.3*10^-20  Na*9.3*10^-12  Na*4.2*10^-19  Na*3.9*10^-14  Na*5.7*10^-11  Na*2.2*10^-10  Na*4.5*10^-10  Na*6.5*10^-10  Na*2.1*10^-10  Na*7.8*10^-11  Na*2.8*10^-11  Na*2.0*10^-10  Na*3.8*10^-11];

kbwd=[Na*1.1*10^-9  Na*5*10^-11  Na*5.2*10^-15  Na*2.6*10^-14  Na*3.6*10^-14  Na*6.1*10^-13  Na*3.2*10^-17  Na*2.9*10^-13  Na*3.5*10^-13  Na*4.4*10^-14  Na*3.9*10^-13  Na*2.4*10^-14  Na*1.2*10^-17  Na*5.0*10^-13  Na*2.5*10^-14  1.4*10^-4  1.4*10^-4  12  9.5*10^3  3.0*10^-5  80  1.5*10^3];

%% General reaction rates (backward - forward)

r1= kbwd(1)*(mol(2)/v)*(mol(3)/v) - kfwd(1)*(mol(1)/v);
r2= kbwd(2)*(mol(5)/v)*(mol(6)/v) - kfwd(2)*(mol(4)/v);
r3= kbwd(3)*(mol(7)/v)*(mol(8)/v) - kfwd(3)*(mol(4)/v)*(mol(1)/v);
r4= kbwd(4)*(mol(2)/v)*(mol(9)/v) - kfwd(4)*(mol(1)/v)*(mol(3)/v);
r5= kbwd(5)*(mol(10)/v)*(mol(3)/v) - kfwd(5)*(mol(1)/v)*(mol(6)/v);
r6= kbwd(6)*(mol(2)/v)*(mol(8)/v) - kfwd(6)*(mol(1)/v)*(mol(6)/v);
r7= kbwd(7)*(mol(11)/v)*(mol(3)/v) - kfwd(7)*(mol(1)/v)*(mol(2)/v);
r8= kbwd(8)*(mol(12)/v)*(mol(2)/v) - kfwd(8)*(mol(5)/v)*(mol(1)/v);
r9= kbwd(9)*(mol(7)/v)*(mol(3)/v) - kfwd(9)*(mol(5)/v)*(mol(1)/v);
r10= kbwd(10)*(mol(13)/v)*(mol(8)/v) - kfwd(10)*(mol(5)/v)*(mol(1)/v);
r11= kbwd(11)*(mol(5)/v)*(mol(8)/v) - kfwd(11)*(mol(4)/v)*(mol(3)/v);
r12= kbwd(12)*(mol(14)/v)*(mol(8)/v) - kfwd(12)*(mol(4)/v)*(mol(2)/v);
r13= kbwd(13)*(mol(4)/v)*(mol(9)/v) - kfwd(13)*(mol(12)/v)*(mol(8)/v);
r14= kbwd(14)*(mol(14)/v)*(mol(8)/v) - kfwd(14)*(mol(7)/v)*(mol(6)/v);
r15= kbwd(15)*(mol(14)/v)*(mol(9)/v) - kfwd(15)*(mol(7)/v)*(mol(3)/v);
r16= kbwd(16)*(mol(9)/v) - kfwd(16)*(mol(3)/v)*(mol(3)/v);
r17= kbwd(17)*(mol(8)/v) - kfwd(17)*(mol(3)/v)*(mol(6)/v);
r18= kbwd(18)*(mol(12)/v) - kfwd(18)*(mol(3)/v)*(mol(5)/v);
r19= kbwd(19)*(mol(15)/v) - kfwd(19)*(mol(6)/v)*(mol(6)/v);
r20= kbwd(20)*(mol(7)/v) - kfwd(20)*(mol(6)/v)*(mol(13)/v);
r21= kbwd(21)*(mol(11)/v) - kfwd(21)*(mol(2)/v)*(mol(2)/v);
r22= kbwd(22)*(mol(7)/v) - kfwd(22)*(mol(2)/v)*(mol(5)/v);

%% Now we write rate of each component (These are production rates)

p1=v*(r1 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10);
p2=v*(-r1 - r4 - r6 + r7 - r8 + r12 + 2*(r21) + r22);
p3=v*(-r1 + r4 - r5- r7 - r9 + r11 + r15 + 2*(r16) + r17 + r18);
p4=v*(r2 + r3 + r11 + r12 - r13);
p5=v*(-r2 + r8 + r9 + r10 - r11 + r18 + r22);
p6=v*(-r2 + r5 + r6 + r14 + r17 + (2*r19) + r20);
p7=v*(-r3 - r9 + r14 + r15 - r20 - r22);
p8=v*(-r3 - r6 - r10 - r11 - r12 + r13 - r14 - r17);
p9=v*(-r4 - r13 - r15 - (r16));
p10=v*(-r5);
p11=v*(-r7 - r21);
p12=v*(-r8 + r13 - r18);
p13=v*(-r10 + r20);
p14=v*(-r12 - r14 - r15);
p15=v*(-r19);

dydt=[p1;p2;p3;p4;p5;p6;p7;p8;p9;p10;p11;p12;p13;p14;p15];

end