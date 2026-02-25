%函数功能：采用ls准则估计信道
function[output,H_out]=ls_estimation(input,H,pilot_sequence,Np,pilot_interval)
%输入：intput:Nfft*Nsym维，解调后得到的ofdm信号数据信号
%H_ifft为导频矩阵Nffy*Np，pilot_sequence发送的导频复数序列
%输出：output,经过估计信道后得到的OFDM信号

[N,NL]=size(input);
output=zeros(N,NL);
i=1;
k=1;

input_tem=input;%input_tem为y_FFT
for i=1:1:Np
    H_out(:,i)=H(:,i)./(pilot_sequence(:,i)); %导频算出来的H
end

%H_out=H(1,1)/(pilot_sequence(1,1));
q=1;
b=1;
while q<=Np
    h=inv(diag(H_out(:,b),0));
    Y=input_tem(:,k:(k+pilot_interval-1));  %相邻两导频间隔中间的数据符号的h用的是前一个导频处的h
    output(:,k:(k+pilot_interval-1))=h*Y;
    k=k+pilot_interval;
    q=q+1;
    b=b+1;
end