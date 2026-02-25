%函数功能为信道估计
%output为信道估计后得到的信号
%input为1或者2，分别对应于LS估计和MMSE估计
function [output,h]=Channel_estimation(input,Deletepilot_Data,pilot_seq,H,Np,pilot_interval)
if(input==1)
    [output,h]=ls_estimation(Deletepilot_Data,H,pilot_seq,Np,pilot_interval);
else
    output=mmse_estimation(Deletepilot_Data,H,pilot_seq);
end
end
