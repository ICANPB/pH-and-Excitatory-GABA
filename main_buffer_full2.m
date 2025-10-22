F=96485;s_r_v=0.035*100*F;
gamma=(s_r_v/F)*10^(-2);
tao=1000;
P_KL=s_r_v*4*10^(-8);P_NaL=s_r_v*2*10^(-9);P_ClL=s_r_v*1*10^(-8);%P_NaL=rrr*s_r_v*2*10^(-9);
%Kbar0=(c_K_i-c_K_o*exp(-V/26.64))*(1/(1-exp(-V/26.64)))*(V/(V-26.64*log(c_K_o/c_K_i)))
pc=((30/(4*pi*(2.5)^2))*26.64/(9648500))*(10^7);
c_Na_i=XX3(5);c_Na_o=155-c_Na_i;c_K_o=XX3(4);c_K_i=100-c_K_o;
r=(c_K_i-c_K_o)/(c_Na_o-c_Na_i);c_Gl_o=c_K_o+r*c_Na_o;c_Gl_i=c_K_i+r*c_Na_i;
Glbart=c_Gl_o;P_Kgl=pc/Glbart;P_Nagl=r*P_Kgl;

P_gluK=s_r_v*P_Kgl*pi*(10^(-8));P_gluNa=s_r_v*P_Nagl*pi*(10^(-8));glu=0;gaba=0;

c_H_i=10^(-4.2);c_HCO_i=15;c_CO_i=1.35;KC=c_H_i*c_HCO_i/c_CO_i;c_HCO_o=25;

c_HB_i=20;c_B_i=40;KB=c_H_i*c_B_i/c_HB_i;

krb=1;kfb=krb*KB;krc=1;kfc=krc*KC;

I_pump=0.048;G_KV=20;G_NaV=30;
l_t=25000000;dt=0.025;l_t=1000;
l_t=60000000;
stepc=10;t_tsee=stepc:stepc:l_t;l_tc=length(t_tsee);
X_inp=XX3;
belta=7;X_inp=[0,0,0,4,20,6];c_K_t=4+belta*96;c_Cl_t=139+belta*6;c_Na_t=135+belta*20;

X_inp=XB1;
%n1=10;n2=10;phase_x=linspace(24.43,24.45,n1);phase_y=linspace(17.902,17.905,n2);
%cor_pha=[0,phase_x(4),phase_y(3)]';cor_con=t1*cor_pha+orig';X_inp=X_cal(cor_con);
%X_inp=cycle5(xmin,2:7);
%bb=9600000+103896;X_inp=X_reco1(bb,2:7);
%X_inp=[0,0,0,4,20,6];
%X_inp=pump_0675_kcc003_2(476,2:7);
%X_inp=pump_0675_nokcc2(444,2:7);

dA=-110+(X_inp(:,8)+X_inp(:,9)+2*X_inp(:,10)-X_inp(:,7));%dAr=-(X_reco1(:,9)+X_reco1(:,10)+2*X_reco1(:,11)-X_reco1(:,8))+dA;
%X_inp=XB2;
X_inp(6)=X_inp(6);%X_inp=[0,0,0,4,20,6];
%nnn=418;dA=aa4(nnn,1)+(X_inp(:,8)+X_inp(:,9)+2*X_inp(:,10)-X_inp(:,7));
%nnn=54;mmm=aa1;X_inp(1:6)=X_cal(mmm(nnn,5),[mmm(nnn,2),mmm(nnn,3),mmm(nnn,4)]);X_inp(7:10)=[mmm(nnn,6),mmm(nnn,7),60-mmm(nnn,8),mmm(nnn,8)];
%X_inp=XB2;
%nnn=6;dA=-88+nnn;X_inp=X_r1_seed(2:7,nnn);%1 14
%nnn=483;dA=dag5(nnn);X_inp=X_cal3(aag5(nnn,2),aag5(nnn,3),aag5(nnn,4),dag5(nnn));
X_reco1=zeros(l_tc,11);X_RTM=zeros(1,10);A_reco=zeros(l_tc,1);Y_RTM=zeros(1,20);XXO=XB1;
V=(1000/gamma)*(XXO(5)-XXO(4)/belta-XXO(6)+(c_K_t-c_Na_t+c_Cl_t)/(2*belta)+(-110)/2);
c_H_o=10^(-4.4);c_H_i=XB1(7);c_Na_i=XB1(5);c_Na_o=c_Na_t-belta*XXO(5);
E_H=26.64*log(c_H_o/c_H_i);E_Na=26.64*log(c_Na_o/c_Na_i);E_HCO=26.64*log(15/25);

U_NH=0.001;U_NHO=U_NH*(log((c_Na_o*c_H_i)/(c_Na_i*c_H_o)))/((3*E_HCO-E_Na-2*V)/26.64);

I_NH=U_NH*log((c_Na_o*c_H_i)/(c_Na_i*c_H_o));%I_VH=2*I_NH;
%I_NH=0;
G_RTM(2)=P_gluK;G_RTM(3)=P_gluNa;Z_RTM=[XXO(4),(c_K_t-XXO(4))/belta,c_Na_o,XXO(5),V,I_NH];
I_pump0=(0.8/(1+exp((25-XB1(5))/3)))*(1/(1+exp(3.5-XB1(4))));
r2=(1/(1+exp((25-XB1(5))/3)))*(1/(1+exp(6-XB1(4))));
rnak=I_pump0/r2;
%X_inp=XX5;
%XX4 b7 steady state XX5 b7 -102 XX6 b1 -94.7 XX7 b7 pump06 XX9 b1 -99.3
% XX10 b1 gamma 0.35 unak 0.8 a100 XX11 a87.2 XX12 a87.6 XX13 a76.2 
% XX14 a76.1 XX15 89 XX16 67 XX17 kcc0.03 pump 0.8 XX18 kcc0.03 pump 0.69
% XX19 Kcc003 pump0.68 (hb0.14) XX20 kcc003 pump 0.67 (no) 
% XX21 kcc003 pump0.675 (hb 0.05) XX22 sp glu0.90 XX23 glu0.91
% XX24 glu0.95 XX25 glu1 XX26 1.1 XX27 1.2 XX28 1.3 XX29 1.5 XX30 1.8 
% XX31 2 XX32 2.4 XX33 2.8 XX34 3 XX35 3.2 XX36 3.3 XX37 3.35 XX38 3.37
% XX39 3.39 XX40 3.4 XX41 3.41
% XX42 XX21 db fixed point
% XX51 nokcc pump067(0.02) XX52 nokcc pump 068(0.2) XX53 nokcc pump0675(0.11)
% XX54 nokcc pump0675 pkl2.6
% XX55 kcc003 pump 0.8
for i2=1:1

    X_RTM(:)=X_inp(:);%X_RTM(1)=(1000/gamma)*(X_RTM(6)-X_RTM(5)/belta-X_RTM(7)+(c_K_t-c_Na_t+c_Cl_t)/(2*belta)+dA/2);
    %X_RTM(:)=X_fig7_001_cyc_seeds(5,2:11);
    for i1=1:l_t

        tt1=0*l_t;tt2=0.5*l_t;
        if (i1>tt1)&&(i1<tt2)
            glu=0;
            %0.17 0.51 0.105 0.254 0.195 0.145 0.515
            %glu=pump_fix_rest2(100,8);
            %glu=pump_0675_kcc003_2(476,8);
            %glu=pump_0675_nokcc2(444,8);
            gaba=0.5;
            %gaba=mmm(nnn,1);
            a=1;
            %dA=-67-33*(i1-tt1)/(tt2-tt1);
        else
            glu=0;
            gaba=0;
            %dA=-100+33*(i1)/(tt1);
            %glu=2-2*(i1-tt2)/(l_t-tt2);
        end
        G_RTM(1)=glu;G_RTM(4)=gaba;

        Y_RTM(:)=[P_KL,P_NaL,P_ClL,c_K_t,c_Na_t,c_Cl_t,tao,dA,gamma,G_KV,G_NaV,belta,kfc,krc,kfb,krb,c_CO_i,U_NH,rnak,U_NHO];
        k1=RTM_buffer_full2(X_RTM,Y_RTM,Z_RTM,G_RTM);k2=RTM_buffer_full2(X_RTM+(dt/2)*k1,Y_RTM,Z_RTM,G_RTM);
        k3=RTM_buffer_full2(X_RTM+(dt/2)*k2,Y_RTM,Z_RTM,G_RTM);k4=RTM_buffer_full2(X_RTM+dt*k3,Y_RTM,Z_RTM,G_RTM);

        X_RTM=X_RTM+(dt/6)*(k1+2*k2+2*k3+k4);

        for i4=1:3
            if X_RTM(i4)>1
                X_RTM(i4)=1;
            elseif X_RTM(i4)<0
                X_RTM(i4)=0;
            end
        end

        if rem(i1,stepc)==0
            ii1=i1/stepc;
            X_reco1(ii1,2:11)=X_RTM;
        end

    end
    dAr=-(X_reco1(:,9)+X_reco1(:,10)+2*X_reco1(:,11)-X_reco1(:,8))+dA;
    X_reco1(:,1)=(1000/gamma)*(X_reco1(:,6)-X_reco1(:,5)/belta-X_reco1(:,7)+(c_K_t-c_Na_t+c_Cl_t)/(2*belta)+dAr/2);

end