
close all
clear all
clc
%--------------------------------------------------------------
%%-----------1. Proposed Method的信号生成----------

%SIMULATION PARAMETERS
num_frames = 1; % number of frames to be simulated
FFT_len = 512; % length of the FFT/IFFT (#subcarriers)
chan_len = 10; % actual number of channel taps
fade_var_1D = 0.5; % 1D fade variance of the channel impulse response
preamble_len = 128; % length of the preamble (training sequence)
num_bit = 1024; % number of data bits per OFDM frame (overall rate is 2)
cp_len=num_bit/4;
num_sym=num_bit/2;
SNR_dB_arr = 5:5:25;
len_SNR=length(SNR_dB_arr);
n_iter=1:10;

%%-----------2. Conventional Method的参数设计----------
%PRM 生成传统OFDM信号（周期性导频结构）的参数
% -----------PARAMETERS---------
Nfft=512; 
%num_bit=1024;
N_CP=Nfft/4; % Ng=Nfft/4 ,循环前缀cp的长度
Nofdm=Nfft+N_CP; % 一个ofdm符号的比特数，Nofdm=Nfft+Ng,Ng是cp的长度
Nps=4; % Pilot Spacing导频间隔
Np=Nfft/Nps; %Number of pilots per OFDM symbol每个OFDM符号的导频数
Nbps=4;
Nsym=100;%符号序列长度
M=4;
%%-----------分配存储空间----------

MMSE_h_preamble=zeros(1,len_SNR);
MSE_h=zeros(len_SNR,length(n_iter));
ber_arr=zeros(len_SNR,length(n_iter));
MSE_Proposed=zeros(1,len_SNR);
MSE_LS=zeros(1,len_SNR);
MSE_LS_DFT=zeros(1,len_SNR);
MSE_MMSE=zeros(1,len_SNR);
BER_Proposed=zeros(1,len_SNR);
BER_LS=zeros(1,len_SNR);
BER_LS_DFT=zeros(1,len_SNR);
BER_MMSE=zeros(1,len_SNR);
SE_Proposed=zeros(1,len_SNR);
SE_LS=zeros(1,len_SNR);
SE_LS_DFT=zeros(1,len_SNR);
SE_MMSE=zeros(1,len_SNR);

%--------------------------------------------------------------------------
%                        PREAMBLE GENERATION
preamble_data = randi([0 1],1,2*preamble_len);
preamble_qpsk = qammod(reshape(preamble_data, log2(M),[]),M,'InputType','bit','UnitAveragePower',true);
%preamble_qpsk =  sqrt(0.5)*(1-2*preamble_data(1:2:end)+1i*(1-2*preamble_data(2:2:end)));
% Avg. power of preamble part must be equal to avg. power of data part
preamble_qpsk_ifft = ifft(preamble_qpsk);
%--------------------------------------------------------------------------
%                    Channel estimation matrix based on preamble
s1_matrix = zeros(preamble_len-chan_len+1,chan_len); 
for i1 = 1:preamble_len-chan_len+1
    s1_matrix(i1,:) = preamble_qpsk_ifft(chan_len+i1-1:-1:i1);  
end
Chan_Est_Matrix = inv(s1_matrix'*s1_matrix)*s1_matrix'; 
%--------------------------------------------------------------------------

    %--------------------------------------------------------------------------
for frame_cnt = 1:num_frames
    %                           TRANSMITTER
    
    %%-----------1. Proposed Method的信号生成----------
    %Source
    data = randi([0 1],1,num_bit); % data
    % QPSK mapping 
    mod_sig = sqrt(0.5)*(1-2*data(1:2:end) + 1i*(1-2*data(2:2:end)));
    % IFFT operation
    T_qpsk_sig = ifft(mod_sig); % T stands for time domain
    % inserting cyclic prefix and preamble
    T_trans_sig = [preamble_qpsk_ifft T_qpsk_sig(end-cp_len+1:end) T_qpsk_sig]; 
    
    %%-----------2. Conventional Method的发射信号生成----------
    [msgint,TX_ofdm,Xp,pilot_loc] = X_OFDM_gen();
    

    for k=1:len_SNR
        
        SNR_dB =SNR_dB_arr(k); % SNR per bit in dB (in logarithmic scale)
        % SNR parameters - overall rate is 2
        SNR = 10^(0.1*SNR_dB); % SNR per bit in linear scale
        noise_var_1D = 0.5*2*2*fade_var_1D*chan_len/(2*FFT_len*SNR); % 1D noise variance
        
        %--------------------------------------------------------------------------
        %                            CHANNEL & Adding Noise
        sum_len = FFT_len + cp_len + preamble_len + chan_len - 1;
        [fade_chan Y_proposed] = channel_effect(chan_len,SNR_dB,T_trans_sig,sum_len,FFT_len);
        %[h_conventional Y_conventional] = channel_effect(chan_len,SNR_dB,TX_ofdm,Nofdm,Nfft);
       
        h_conventional=fade_chan;
        y_channel = conv(TX_ofdm,fade_chan);
        Y_conventional = awgn(y_channel,SNR_dB);%高斯白噪声
        %----------------------------------------------------

        % Initial Channel estimation
        % estimated fade channel
        est_fade_chan = Chan_Est_Matrix*Y_proposed(chan_len:preamble_len).'; %h_est=inv(s's)s'*y
        est_fade_chan = est_fade_chan.'; % now a row vector
        %得到了初始的基于导频序列的信道估计h0
        
        est_freq_response = fft(est_fade_chan,FFT_len);%估计信道的fft：H
        H_conventional=fft(h_conventional,Nfft);
        
        %--------------------------------------------------------------------------
        %                          RECEIVER 
        %%-----------------1. Proposed Method-----------------------

        % 去导频discarding preamble
        Y_proposed(1:preamble_len) = [];

        % 去循环前缀discarding cyclic prefix and transient samples
        Y_proposed(1:cp_len) = [];
        T_REC_SIG_NO_CP = Y_proposed(1:FFT_len);

       %% PERFORMING THE FFT
        F_REC_SIG_NO_CP = fft(T_REC_SIG_NO_CP);


        %%------------------2. Conventional Method-----------------------
        % guard interval（去循环前缀）
        T_conventional_NO_CP= Y_conventional(N_CP+1:Nofdm);
        %FFT
        F_conventional_NO_CP = fft(T_conventional_NO_CP,Nfft);
        
                
        %--------------------------------------------------------------------------
        %                         不同方法信道估计    

        %%------------------1. Proposed Method：解调-信道估计的迭代-----------------------
        for i=1:length(n_iter)

            %%-----------------计算估计信道的MMSE----------------------- 
            delta_h = est_fade_chan-fade_chan;
            MSE_h(k,i)=sum(abs(delta_h*delta_h'))/sqrt(chan_len);

            %%-------------------解调------------------------------
            % DATA DETECTION-基于ML的判决
            %%每一帧内接收到的Y是不变的
            dec_data = demodulation(est_freq_response,F_REC_SIG_NO_CP,FFT_len);    

            %%-------------------计算误比特率-----------------------       
            % CALCULATING BIT ERRORS IN EACH FRAME
            BER = nnz(data-dec_data);
            ber_arr(k,i)=BER/(num_bit*num_frames);

            %%--------------------利用解调后的数据估计值再次计算信道估计-----------
            [est_fade_chan est_freq_response]= ML_ALG(dec_data,T_REC_SIG_NO_CP,chan_len,FFT_len);

        end %迭代次数的循环
        
        N_data_PM=FFT_len;
        MSE_Proposed(k)=MSE_h(k,length(n_iter)); %Proposed Method最后收敛于的信道估计MSE值
        BER_Proposed(k)=ber_arr(k,length(n_iter)); %Proposed Method最后收敛于的信道估计BER值
        SE_Proposed(k)=(1-BER_Proposed(k))*2*N_data_PM/(Nfft+N_CP);
        
        %%------------------2. Conventional Method-----------------------
        %(1) LS Estimator with Linear Interpolator 
        H_est_LS = LS_CE(F_conventional_NO_CP,Xp,pilot_loc,Nfft,Nps,'spline');
        MSE_LS(k)=(H_conventional-H_est_LS)*(H_conventional-H_est_LS)'/(Nfft*Nsym);
        %LS_data = OFDM_demod(F_conventional_NO_CP,H_est_LS);
        %qam_data_rx=F_conventional_NO_CP./H_est_LS;
        %LS_data =  reshape(qamdemod(qam_data_rx,M,'OutputType','bit','UnitAveragePower',true),1,[]);
        LS_data = demodulation(H_est_LS,F_REC_SIG_NO_CP,FFT_len);
        BER_LS(k)=nnz(data-LS_data )/(num_bit*num_frames);
        N_data_OFDM=Nfft-Np;
        SE_LS(k)=(1-BER_LS(k))*2*N_data_OFDM/(Nfft+N_CP);
        
        %(2) LS Estimator with Spline Cubic Interpolator - DFT Based
        h_est = ifft(H_est_LS,Nfft);
        h_DFT = h_est(1:chan_len);
        H_DFT = fft(h_DFT,Nfft); 
        MSE_LS_DFT(k)=(H_conventional-H_DFT)*(H_conventional-H_DFT)'/(Nfft*Nsym);
%       LS_DFT_data = OFDM_demod(F_conventional_NO_CP,H_DFT);
%       BER_LS_DFT(k)=nnz(msgint-LS_DFT_data)/((Nfft-Np)*Nsym);
        LS_DFT_data = demodulation(H_DFT,F_REC_SIG_NO_CP,FFT_len);
        BER_LS_DFT(k)=nnz(data-LS_DFT_data )/(num_bit*num_frames);
        SE_LS_DFT(k)=(1-BER_LS_DFT(k))*2*N_data_OFDM/(Nfft+N_CP);
        
%         %(3) MMSE Estimator
%         H_est_MMSE = MMSE_CE(F_conventional_NO_CP,Xp,pilot_loc,Nfft,Nps,fade_chan,SNR_dB);
        Rhh = H_conventional'*H_conventional;
        W = Rhh/(Rhh+(1/SNR_dB)*eye(Nfft));
        H_est_MMSE = H_est_LS*W;
        MSE_MMSE(k)=(H_conventional-H_est_MMSE)*(H_conventional-H_est_MMSE)'/(Nfft*Nsym);
%         MMSE_data = OFDM_demod(F_conventional_NO_CP,H_est_MMSE);
%         BER_MMSE(k)=nnz(msgint-MMSE_data)/((Nfft-Np)*Nsym);
        MMSE_data = demodulation(H_est_MMSE,F_REC_SIG_NO_CP,FFT_len);
        BER_MMSE(k)=nnz(data-MMSE_data )/(num_bit*num_frames);
        SE_MMSE(k)=(1-BER_MMSE(k))*2*N_data_OFDM/(Nfft+N_CP);
        
    end %信噪比SNR的循环

end %帧数的循环

%SE=(1-BER)*N_data*R*2/(nfft+ncp);

figure(1)
semilogy(SNR_dB_arr,MSE_Proposed,'m--+','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,MSE_LS,'c--*','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,MSE_LS_DFT,'b-o','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,MSE_MMSE,'g--v','LineWidth',1);
hold on;
title('SNR - MSE using different method');
xlabel('SNR(dB)');
ylabel('MSE');
legend('Proposed Method','LS- Spline','LS-DFT Based','MMSE');
grid on;

figure(2)
semilogy(SNR_dB_arr,BER_Proposed,'m--+','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,BER_LS,'c--*','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,BER_LS_DFT,'b-o','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,BER_MMSE,'g--v','LineWidth',1);
hold on;
title('SNR - BER using different method');
xlabel('SNR(dB)');
ylabel('BER');
legend('Proposed Method','LS- Spline','LS-DFT Based','MMSE');
grid on;

figure(3)
semilogy(SNR_dB_arr,SE_Proposed,'m--+','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,SE_LS,'c--*','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,SE_LS_DFT,'b-o','LineWidth',1);
hold on;
semilogy(SNR_dB_arr,SE_MMSE,'g--v','LineWidth',1);
hold on;
title('SNR - SE using different method');
xlabel('SNR(dB)');
ylabel('Spectual Efficiency');
legend('Proposed Method','LS- Spline','LS-DFT Based','MMSE');
grid on;