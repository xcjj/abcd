%函数功能为添加导频信号，导频添加方式为：块状
%input:pilot_bit 1*256向量，pilot_inter 间隔为5
%output：pilot_seq
function [output,count,pilot_seq]=insert_pilot_f(input,pilot_bit,pilot_inter)
[N,NL]=size(input);%128 1000
[data_outI,data_outQ]=qpsk_modulation(pilot_bit);%导频复信号
pilot_symbol=data_outI+1i*data_outQ;
pilot_seq=reshape(pilot_symbol,N,1);%转化为列向量便于插入
output=zeros(N,(NL+fix(NL/pilot_inter))); %fix为向0方向取整
count=0;  %记录插入导频信号的次数
i=1;
%首先插入到第一行前面，之后每隔pilot_inter个符号插入一个导频序列
while i<(NL+fix(NL/pilot_inter)) %每隔pilot_inter个符号插入一个导频序列
    output(:,i)=pilot_seq;
    count=count+1;
    if count*pilot_inter<=NL
        output(:,(i+1):(i+pilot_inter))=input(:,((count-1)*pilot_inter+1):count*pilot_inter);
    else
        %主要针对帧长度不能整除导频间隔的情况
        output(:,(i+1):(i+pilot_inter+NL-count*pilot_inter))=input(:,((count-1)*pilot_inter+1):NL);
    end
    i=i+pilot_inter+1;
end
end
