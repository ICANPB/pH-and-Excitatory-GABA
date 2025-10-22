c_H_i=10^(-4.2);c_HCO_i=15;c_CO_i=1.35;KC=c_H_i*c_HCO_i/c_CO_i;

krc=1;kfc=krc*KC;

c_HB_i=36.33;c_HB_i=20;
c_B_i=60-c_HB_i;KB=c_H_i*c_B_i/c_HB_i;

krb=1;kfb=krb*KB;

l_t=20000000;dt=0.01;stepc=10000;t_tsee=stepc:stepc:l_t;l_tc=length(t_tsee);
X_Br1=zeros(l_tc,4);I_Br=zeros(l_tc,1);

X_inp=[c_H_i,c_HCO_i,c_HB_i,c_B_i];
Y_RTM=[kfc,krc,kfb,krb,c_CO_i];
X_RTM=X_inp;

for i1=1:l_t

    tt1=0.25*l_t;tt2=0.75*l_t;
    if (i1>tt1)&&(i1<tt2)
        I=2*10^(-5);
        a=1;
    else
        I=0;
    end
    G_RTM=I;

    k1=RTM_buffer(X_RTM,Y_RTM,G_RTM);k2=RTM_buffer(X_RTM+(dt/2)*k1,Y_RTM,G_RTM);
    k3=RTM_buffer(X_RTM+(dt/2)*k2,Y_RTM,G_RTM);k4=RTM_buffer(X_RTM+dt*k3,Y_RTM,G_RTM);

    X_RTM=X_RTM+(dt/6)*(k1+2*k2+2*k3+k4);

    if rem(i1,stepc)==0
        ii1=i1/stepc;
        X_Br1(ii1,:)=X_RTM;
        I_Br(ii1,:)=I;
    end
end