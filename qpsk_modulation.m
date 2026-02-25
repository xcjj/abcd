%qpsk调制
%data_in为输入数据
%data_outI，data_outQ为映射后的星座数据
function [data_outI,data_outQ]=qpsk_modulation(data_in)
Kmod=1/sqrt(2);%归一化系数
L=length(data_in)/2;%I,Q支路输出的长度
%IQ初始化
data_outI=zeros(1,L);
data_outQ=zeros(1,L);
for k=1:L
    data_outI(k)=Kmod*(1-2*data_in(2*k-1));
    data_outQ(k)=Kmod*(1-2*data_in(2*k));
end