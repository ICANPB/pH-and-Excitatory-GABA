function [XX] = RTM_buffer_full2(X,Y,Z,G)
%UNTITLED2 此处提供此函数的摘要
%   此处提供详细说明
XX=zeros(1,10);

m=X(1);h=X(2);n=X(3);c_K_o=X(4);c_Na_i=X(5);c_Cl_i=X(6);c_H_i=X(7);c_HCO_i=X(8);c_HB_i=X(9);c_B_i=X(10);

P_KL=Y(1);P_NaL=Y(2);P_ClL=Y(3);c_K_t=Y(4);c_Na_t=Y(5);c_Cl_t=Y(6);
tao=Y(7);dA=Y(8);gamma=Y(9);G_KV=Y(10);G_NaV=Y(11);belta=Y(12);
kfc=Y(13);krc=Y(14);kfb=Y(15);krb=Y(16);c_CO_i=Y(17);U_NH=Y(18);rnak=Y(19);U_NHO=Y(20);

c_HCO_o=24;c_H_o=10^(-4.4);

c_K_o_or=Z(1);c_K_i_or=Z(2);c_Na_o_or=Z(3);c_Na_i_or=Z(4);V_or=Z(5);I_NHo=Z(6);

%c_K_o_or=Z(1);c_Na_i_or=Z(2);c_K_i_or=c_K_t-c_K_o_or;c_Na_o_or=c_Na_t-c_Na_i_or;

c_K_i=(c_K_t-c_K_o)/belta;c_Cl_o=c_Cl_t-c_Cl_i*belta;c_Na_o=c_Na_t-c_Na_i*belta;

dAr=dA-(X(:,8)+X(:,9)+2*X(:,10)-X(:,7));
V=(1000/gamma)*(c_Na_i-c_K_o/belta-c_Cl_i+(c_K_t-c_Na_t+c_Cl_t)/(2*belta)+dAr/2);

r_Kbar=((c_K_i-c_K_o*exp(-V/26.64))/(c_K_i_or-c_K_o_or*exp(-V/26.64)))*((V-26.64*log(c_K_o_or/c_K_i_or))/(V-26.64*log(c_K_o/c_K_i)));
r_Nabar=((c_Na_i-c_Na_o*exp(-V/26.64))/(c_Na_i_or-c_Na_o_or*exp(-V/26.64)))*((V-26.64*log(c_Na_o_or/c_Na_i_or))/(V-26.64*log(c_Na_o/c_Na_i)));
%r_Nabar=1;r_Kbar=1;
g_Na=G_NaV*r_Nabar;g_K=G_KV*r_Kbar;

E_Na=26.64*log(c_Na_o/c_Na_i);

dnavt=-gamma*g_Na*(m^3)*h*(V-E_Na);dkvt=gamma*g_K*(n^4)*(V-26.64*log(c_K_o/c_K_i));

P_gluK=G(1)*G(2);P_gluNa=G(1)*G(3);gaba=G(4);

dkt=(P_KL+P_gluK)*(V/26.64)*(c_K_i-c_K_o*exp(-V/26.64))/(1-exp(-V/26.64));

if V==0
    dkt=(P_KL+P_gluK)*(c_K_i-c_K_o);
end

dnat=-(P_NaL+P_gluNa)*(V/26.64)*(c_Na_i-c_Na_o*exp(-V/26.64))/(1-exp(-V/26.64));
if V==0
    dnat=-(P_NaL+P_gluNa)*(c_Na_i-c_Na_o);
end

dclt=(1+25*gaba)*P_ClL*(V/26.64)*(c_Cl_i-c_Cl_o*exp(V/26.64))/(1-exp(V/26.64));

dhcot=(0.2*25*gaba)*P_ClL*(V/26.64)*(c_HCO_i-c_HCO_o*exp(V/26.64))/(1-exp(V/26.64));
if V==0
    dclt=(1+25*gaba)*P_ClL*(c_Cl_i-c_Cl_o);
end

I_KCC2=0.3*log((c_K_i*c_Cl_i)/(c_K_o*c_Cl_o));
if I_KCC2<0
    I_KCC2=0;
end

E_HCO=26.64*log(c_HCO_i/c_HCO_o);
I_NHO=U_NHO*((3*E_HCO-E_Na-2*V)/26.64);
%I_NKCC1=(0/(1+exp(16-c_K_o)))*(log((c_K_i*c_Cl_i)/(c_K_o*c_Cl_o))+log((c_Na_i*c_Cl_i)/(c_Na_o*c_Cl_o)));
if I_NHO<0
    I_NHO=0;
end

I_NH=U_NH*log((c_Na_o*c_H_i)/(c_Na_i*c_H_o));
if I_NH<0
    I_NH=0;
end
%I_NH=0;I_NHo=0;
if U_NH==0
    I_NHo=0;
end

%dhcot=(0.15*gaba*P_ClL)*(V/26.64)*(12-24*exp(V/26.64))/(1-exp(V/26.64));

%denak0=3*26.64*log(c_Na_o_or/c_Na_i_or)-2*26.64*log(c_K_o_or/c_K_i_or)-V_or;
%denakt=3*26.64*log(c_Na_o/c_Na_i)-2*26.64*log(c_K_o/c_K_i)-V;
%rnak=denak0/denakt;%rnak=1;
I_pump=(rnak/(1+exp((25-c_Na_i)/3)))*(1/(1+exp(6-c_K_o)));

%I_pump=rnak*(1-((((c_Na_o)/c_Na_i)^3)*((c_K_i)/c_K_o)^2)*exp((-389.7-V)/26.64));

%I_pump=rnak*(0.299510717130278/(1+exp((25-c_Na_i)/3)))*(1/(1+exp(3.5-c_K_o)));
%I_pump=0.041561701705423;%XX17 rest
%I_pump=0.062287865279219;%XX17 glu=0.17 low
%I_pump=0.062613589647600;%XX17 glu=0.17 high
%I_pump=0.041274932667604; %XX21 rest
%I_pump=0.0771362;
%I_pump=0.0590905;
%I_pump=0.74;
%I_pump=0.046452276709293;
%I_pump=0.211828564789617;
%I_pump=0.122167104379708;
%I_pump=0.122630583295572;
%I_pump=0.131230277969787;
%I_pump=0.141236867641224;

%I_pump=0.135833351227921;
%I_pump=0.0859281;
%I_pump=0.750322270480479;
%I_pump=0.103280532983232;
%I_pump=0.108659973040636;
%I_pump=0.1419408;

XX(1)=((0.32*(V+54))/(1-exp(-(V+54)/4)))*(1-m)-((0.28*(V+27))/(exp((V+27)/5)-1))*m;
XX(2)=(0.128*exp(-(V+50)/18))*(1-h)-(4/(1+exp(-(V+27)/5)))*h;
XX(3)=((0.032*(V+52))/(1-exp(-(V+52)/5)))*(1-n)-(0.5*exp(-(V+57)/40))*n;
XX(4)=(dkt+dkvt-2*I_pump+I_KCC2)*belta/tao;
XX(5)=(dnat+dnavt-3*I_pump+I_NH-I_NHO)/tao;
XX(6)=(dclt-I_KCC2)/tao;
XX(7)=-krc*(c_HCO_i*c_H_i)+kfc*c_CO_i-krb*(c_B_i*c_H_i)+kfb*c_HB_i-(I_NH+2*I_NHo)/tao;
XX(8)=-krc*(c_HCO_i*c_H_i)+kfc*c_CO_i+(dhcot-3*I_NHO)/tao;
XX(9)=krb*(c_B_i*c_H_i)-kfb*c_HB_i;
XX(10)=-krb*(c_B_i*c_H_i)+kfb*c_HB_i;
end








