%%该函数是proposed method的主函数

close all
clear all;clc

%---------------- 参数设计 ------------------------------------
SNR_dB =-10:2:20; % SNR per bit in dB (in logarithmic scale)
num_frames = 1; % number of frames to be simulated
Nsym=100; %每一帧有10个OFDM符号，每个OFDM符号有128个子载波
Ns=50000;%总采样点数，分辨率
Nfft =256; % length of the FFT/IFFT (#subcarriers)
%fade_var_1D = 0.5; % 1D fade variance of the channel impulse response
Nsym_preamble = 4; % 前导码的OFDM符号个数
NrTime=Nsym+Nsym_preamble; %时变信道采样个数
Ncp =Nfft/4; %频域循环前缀
M=4; %QPSK
method='psk'; %调制解调方法
num_bit_data = Nsym*log2(M)*Nfft; % number of data bits per OFDM frame (overall rate is 2)
num_bit_preamble = Nsym_preamble*log2(M)*Nfft;
n_iter=1:5;
f_delta=15e3;
fs=(Nfft)*f_delta;                
f0=2.7e9; %载波频率
c=3.0e8;
v=[20 40 80 120 160 240 320]./3.6; %移动速度m/s
fd=v.*f0/c; %fd=[50 100 200 300 400 600 800];
sta_num=10000; %仿真次数

%---------------- 分配存储空间------------------------------------
BER_joint=zeros(length(SNR_dB),length(fd),length(n_iter));
MSE_phase_joint=zeros(length(SNR_dB),length(fd),length(n_iter));
MSE_h_joint=zeros(length(SNR_dB),length(fd),length(n_iter));
MSE_h_kalman=zeros(length(SNR_dB),length(fd));
MSE_phase_kalman=zeros(length(SNR_dB),length(fd));
BER_kalman=zeros(length(SNR_dB),length(fd));

for p=1:length(fd)

%--------------------------------------------------------------------------
%                           信道生成 
ts=1/fs;%ts=1e-7;                                 
index=1:Nfft:NrTime*Nfft;
% [h,~] = Jakes_Flat(fd(p),ts,Ns,Ns);
% h=h(index);
h=gen_channel(fd(p),ts,index,Ns); %ETU300Hz信道
stem(abs(h));
xlabel('time domain sampling index');
ylabel('|h|');

%--------------------------------------------------------------------------
for snr=1:length(SNR_dB)
    SNR=SNR_dB(snr);
    sigma=10^(SNR/10);
    noise=1/sigma.*(randn(Nfft+Ncp,NrTime) + 1i*randn(Nfft+Ncp,NrTime));
        
    ber_tmp=zeros(Nsym,length(n_iter));
    MSE_h_tmp=zeros(Nsym,length(n_iter));
    MSE_phase_tmp=zeros(Nsym,length(n_iter));
    MSE_h_kalman_tmp=zeros(1,Nsym);
    MSE_phase_kalman_tmp=0;
    BER_kalman_tmp=0;
    frm_cnt=0; %蒙特卡洛仿真：仿真次数
    while(frm_cnt<sta_num)
        frm_cnt=frm_cnt+1;

        %--------------------------------------------------------------------------
        %                        TX OFDM GENERATION
        preamble_data = randi([0 M-1],1,Nsym_preamble*Nfft); %生成前导码比特
        preamble_mod = data_generation(preamble_data,M,method); %得到调制后的前导码符号
        data = randi([0 M-1],1,Nsym*Nfft); %生成数据比特流
        data_mod = data_generation(data,M,method);  %%得到调制后的数据符号
        tmp=reshape(data_mod,Nfft,Nsym);   %串并转换
        %scatterplot(data_mod);	
        OFDM_mod=[preamble_mod data_mod];
        data_phase=angle(data_mod).*180/pi;  %计算发射数据符号相位
        channel_input=OFDM_TX(OFDM_mod,Ncp,Nfft,(Nsym_preamble+Nsym));%得到发射的OFDM序列
        %--------------------------------------------------------------------------
        
        %--------------------------------------------------------------------------
        %发射信号经过信道并加噪声
        [m,n]=size(channel_input);
        r=zeros(m,n);
        for t = 1:NrTime
            y = h(t).*channel_input(:,t);
            r(:,t)=awgn(y,SNR,'measured');
        end
        
        %--------------------------------------------------------------------------
        %                          RX OFDM GENERATION
        Y_FFT=OFDM_RX(r,Ncp,Nfft,Nsym);
        Y_preamble=Y_FFT(:,1:Nsym_preamble); %提取导频处的接收序列
        Y_FFT(:,1:Nsym_preamble)=[]; %删除导频处的序列，之后只考虑数据
        
        %--------------------------------------------------------------------------
        %                          接收端信号处理
        
        %基于前导码的信道估计
        preamble_mod_symbol=reshape(preamble_mod,Nfft,Nsym_preamble);
        for i=1:1:Nsym_preamble
            H_preamble=Y_preamble(:,i)./(preamble_mod_symbol(:,i)); %导频算出来的H
            h_p(i)=mean(H_preamble); %时域导频处信道估计
        end
        h_est_0=mean(h_p(1:Nsym_preamble));   %基于前导码信道估计均值作为初始信道估计
        h_real=h((Nsym_preamble+1):end);
        
        %%数据符号的解调和信道估计迭代算法
        %该函数得到算法1&算法2的结果
        [MSE_phase,BER_num,BER,h_est,h_kalman,MSE_h] = Joint_est(SNR,Y_FFT,Nfft,Nsym,M,n_iter,h_est_0,h,data_phase,data,Nsym_preamble);
       
        %计算信道估计误差和解调
        sym_known_h=[];
        X_est_kalman=[];
        for n=1:Nsym        
            for i=1:length(n_iter)
                MSE_h_tmp(n,i)=MSE_h_tmp(n,i)+MSE_h(n,i);%信道估计误差
                ber_tmp(n,i)=ber_tmp(n,i)+BER_num(n,i);  %%解调误比特率
                MSE_phase_tmp(n,i)=MSE_phase_tmp(n,i)+MSE_phase(n,i);
            end
            %%1.加卡尔曼滤波的信道估计误差
            MSE_h_kalman_tmp(n)=MSE_h_kalman_tmp(n)+cal_mse(h_kalman(n),h_real(n));%加卡尔曼的信道估计误差
            X_est_kalman=[X_est_kalman;X_detection(h_kalman(n),Y_FFT(:,n),SNR)];%均衡
        end

        MSE_phase_kalman_tmp=MSE_phase_kalman_tmp+mean(abs((angle(X_est_kalman).*180/pi).'-data_phase));
        dec_data_kalman=demod(X_est_kalman,M,'psk').';
        BER_kalman_tmp=BER_kalman_tmp+sum(abs(data - dec_data_kalman) ~= 0); %误码率                    
       
        if(mod(frm_cnt,(sta_num/10))==0)
            disp(['SNR=',int2str(SNR),'dB, ',int2str(frm_cnt/sta_num*100),'% Completed!']);
        end

    end%仿真次数  
    
    %-----------------------计算蒙特卡洛结果--------------------------
    %%联合估计的信道估计误差、误码率、相位差 
    BER_joint(snr,p,:)= sum(ber_tmp(1:Nsym,:))/(num_bit_data*sta_num);
    MSE_h_joint(snr,p,:)=sum(MSE_h_tmp(1:Nsym,:))/(Nsym*sta_num);
    MSE_phase_joint(snr,p,:)=sum(MSE_phase_tmp(1:Nsym,:))/(Nsym*sta_num);

    %%联合估计+卡尔曼
    MSE_h_kalman(snr,p)=sum(MSE_h_kalman_tmp)/(Nsym*sta_num);
    MSE_phase_kalman(snr,p)=sum(MSE_phase_kalman_tmp)/(Nsym*sta_num);
    BER_kalman(snr,p)=sum(BER_kalman_tmp)/(num_bit_data*sta_num);

end%SNR的循环
end%fd的循环

%联合估计
save('Joint.mat','MSE_h_joint','BER_joint','MSE_phase_joint');
%加卡尔曼
save('kalman.mat','MSE_h_kalman','BER_kalman','MSE_phase_kalman');



