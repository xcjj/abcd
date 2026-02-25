
%%------------信道建模-------------
%发射信号经过信道+噪声后的输出

function [fade_chan Chan_Op] = channel_effect(chan_len,SNR_dB,T_trans_sig,sum_len,FFT_len)
    SNR = 10^(0.1*SNR_dB);
    fade_var_1D = 0.5;
    %noise_var_1D = 0.5*2*2*fade_var_1D*chan_len/(2*FFT_len*SNR); % 1D noise variance
    noise_var_1D = 0.5*2*2*fade_var_1D*chan_len/(FFT_len*SNR); % 1D noise variance
    
    %这里建模为瑞利衰落信道
    fade_chan = sqrt(fade_var_1D)*randn(1,chan_len) + 1i*sqrt(fade_var_1D)*randn(1,chan_len);
    
    %Channel output
    y_channel = conv(T_trans_sig,fade_chan);
    Chan_Op = awgn(y_channel,SNR_dB,'measured');%高斯白噪声
    
% %     white_noise = sqrt(noise_var_1D)*randn(1,sum_len)+ 1i*sqrt(noise_var_1D)*randn(1,sum_len); 
% %     Chan_Op = conv(T_trans_sig,fade_chan) + white_noise; % Chan_Op stands for channel output
