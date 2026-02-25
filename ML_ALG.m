%     
%     %%利用解调后的数据估计值dec_data再次计算信道估计
  
function [chan_est_next chan_est_freq_response]= ML_ALG(dec_data,T_REC_SIG_NO_CP,chan_len,FFT_len)
    dec_data_qpsk_ifft =data_generation(dec_data); %得到Sd的IFFT矩阵
    data_len=length(dec_data)/2;
    
    s1_matrix = zeros(data_len-chan_len+1,chan_len); 
    for i1 = 1:data_len-chan_len+1
        s1_matrix(i1,:) = dec_data_qpsk_ifft(chan_len+i1-1:-1:i1);  
    end
    Chan_Est_Matrix_next = inv(s1_matrix'*s1_matrix)*s1_matrix';
    chan_est_next = Chan_Est_Matrix_next*T_REC_SIG_NO_CP(chan_len:data_len).';
    chan_est_next=chan_est_next.';
    chan_est_freq_response = fft(chan_est_next,FFT_len);%估计信道的fft：H
    