function [XX] = RTM_buffer(X,Y,G)
%UNTITLED2 此处提供此函数的摘要
%   此处提供详细说明
XX=zeros(1,4);

c_H_i=X(1);c_HCO_i=X(2);c_HB_i=X(3);c_B_i=X(4);

I=G;

kfc=Y(1);krc=Y(2);kfb=Y(3);krb=Y(4);c_CO_i=Y(5);

XX(1)=-krc*(c_HCO_i*c_H_i)+kfc*c_CO_i-krb*(c_B_i*c_H_i)+kfb*c_HB_i;
%XX(1)=-krc*(c_HCO_i*c_H_i)+kfc*c_CO_i;
XX(2)=-krc*(c_HCO_i*c_H_i)+kfc*c_CO_i-I;
XX(3)=krb*(c_B_i*c_H_i)-kfb*c_HB_i;
XX(4)=-krb*(c_B_i*c_H_i)+kfb*c_HB_i;

%XX(3)=0;
%XX(4)=0;

end