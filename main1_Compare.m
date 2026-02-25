%%各方法对比的主函数
close all
clear all;clc

%---------------- 参数设计 ------------------------------------
SNR_dB =-10:5:20; % SNR per bit in dB (in logarithmic scale)
num_frames = 1; % number of frames to be simulated
Nsym=100; %每一帧有10个OFDM符号，每个OFDM符号有Nsym个子载波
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
n_iter=1:4;
f0=2.7e9; %载波频率
c=3.0e8;
v=[20 40 80 120 160 240 320]./3.6; %移动速度m/s
fd=v.*f0/c; 
f_delta=15e3;
fs=(Nfft)*f_delta;  
pilot_spacing=[5,10];

sta_num=10000; %仿真次数

%---------------- 分配存储空间------------------------------------
BER_joint=zeros(length(SNR_dB),length(fd),length(n_iter));
MSE_phase_joint=zeros(length(SNR_dB),length(fd),length(n_iter));
MSE_h_joint=zeros(length(SNR_dB),length(fd),length(n_iter));
MSE_h_kalman=zeros(length(SNR_dB),length(fd));
MSE_phase_kalman=zeros(length(SNR_dB),length(fd));
MSE_phase_known_h=zeros(length(SNR_dB),length(fd));
BER_kalman=zeros(length(SNR_dB),length(fd));
BER_known_h=zeros(length(SNR_dB),length(fd));
MSE_h_LS=zeros(length(SNR_dB),length(fd),length(pilot_spacing));
MSE_phase_LS=zeros(length(SNR_dB),length(fd),length(pilot_spacing));
BER_LS=zeros(length(SNR_dB),length(fd),length(pilot_spacing));
MSE_h_MMSE=zeros(length(SNR_dB),length(fd),length(pilot_spacing));
MSE_phase_MMSE=zeros(length(SNR_dB),length(fd),length(pilot_spacing));
BER_MMSE=zeros(length(SNR_dB),length(fd),length(pilot_spacing));

for p=1:length(fd)
%------------------------------信道生成--------------------------------------------                                     
ts=1/fs; %ts=1e-7;                                
index=1:Nfft:NrTime*Nfft;
%index=1:Ns;
% [h,~] = Jakes_Flat(fd(p),ts,Ns,Ns);
% h=h(index);
h=gen_channel(fd(p),ts,index,Ns);
stem(abs(h));
xlabel('time domain sampling index');
ylabel('|h|');

%--------------------------------对每个SNR初始化------------------------------------------
for snr=1:length(SNR_dB)
    SNR=SNR_dB(snr);
    sigma=10^(SNR/10);
    noise=1/sigma.*(randn(Nfft+Ncp,NrTime) + 1i*randn(Nfft+Ncp,NrTime));
    %分配存储空间    
    ber_tmp=zeros(1,length(n_iter));
    MSE_h_tmp=zeros(1,length(n_iter));
    MSE_phase_tmp=zeros(1,length(n_iter));
    MSE_h_kalman_tmp=0;
    MSE_phase_kalman_tmp=0;
    BER_kalman_tmp=0;
    MSE_phase_known_h_tmp=0;
    BER_known_h_tmp=0;
    MSE_h_LS_tmp=zeros(1,length(pilot_spacing));
    MSE_phase_LS_tmp=zeros(1,length(pilot_spacing));
    BER_LS_tmp=zeros(1,length(pilot_spacing));
    MSE_h_MMSE_tmp=zeros(1,length(pilot_spacing));
    MSE_phase_MMSE_tmp=zeros(1,length(pilot_spacing));
    BER_MMSE_tmp=zeros(1,length(pilot_spacing));
    
    frm_cnt=0; %蒙特卡洛仿真：仿真次数索引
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
        %                             发射信号经过信道和加噪声
        [m,n]=size(channel_input);
        r=zeros(m,n);
        for t = 1:NrTime
            y = h(t).*channel_input(:,t);
            r(:,t)=awgn(y,SNR,'measured');
        end
        
        %--------------------------------------------------------------------------
        %                          RX OFDM GENERATION
        Y_FFT=OFDM_RX(r,Ncp,Nfft,Nsym);
        Y_preamble=Y_FFT(:,1:Nsym_preamble); %提取前导码处的接收序列
        Y_FFT(:,1:Nsym_preamble)=[]; %删除导频处的序列，之后只考虑数据
        
        %--------------------------------------------------------------------------
        %                          接收端信号处理
        %基于前导码的初始信道估计
        preamble_mod_symbol=reshape(preamble_mod,Nfft,Nsym_preamble);
        for i=1:1:Nsym_preamble
            H_preamble=Y_preamble(:,i)./(preamble_mod_symbol(:,i)); %导频算出来的H
            h_p(i)=mean(H_preamble); %时域导频处信道估计
        end
        h_est_0=mean(h_p(1:Nsym_preamble));   %前导码的信道估计均值作为初始信道估计
        h_real=h((Nsym_preamble+1):end);
        
        %%1. 数据符号的解调和信道估计迭代算法
        %该函数得到算法1&算法2的结果
        [MSE_phase,BER_num,BER,h_est,h_kalman] = Joint_est(SNR,Y_FFT,Nfft,Nsym,M,n_iter,h_est_0,h,data_phase,data,Nsym_preamble);
        sym_known_h=[];
        X_est_kalman=[];
        MSE_h_kalman_tmp=MSE_h_kalman_tmp+cal_mse(h_kalman,h_real);%加卡尔曼的信道估计误差
        for i=1:length(n_iter)
            MSE_h_tmp(i)=MSE_h_tmp(i)+cal_mse(h_est(:,i),h_real);%信道估计误差
            ber_tmp(i)=ber_tmp(i)+sum(BER_num(:,i));  %%解调误比特率
            MSE_phase_tmp(i)=MSE_phase_tmp(i)+sum(MSE_phase(:,i))/Nsym;
        end
        
        for n=1:Nsym
            %%1.加卡尔曼滤波的信道估计误差
            X_est_kalman=[X_est_kalman;X_detection(h_kalman(n),Y_FFT(:,n),SNR)];%MMSE检测
            %3.若已知真实信道
            sym_known_h=[sym_known_h;X_detection(h_real(n),Y_FFT(:,n),SNR)];  
        end

        MSE_phase_kalman_tmp=MSE_phase_kalman_tmp+mean(abs((angle(X_est_kalman).*180/pi).'-data_phase));
        dec_data_kalman=demod(X_est_kalman,M,'psk').';
        BER_kalman_tmp=BER_kalman_tmp+sum(abs(data - dec_data_kalman) ~= 0); %误码率
   
        %3.若已知真实信道的解调误差
        MSE_phase_known_h_tmp=MSE_phase_known_h_tmp+mean(abs((angle(sym_known_h).*180/pi).'-data_phase));
        dec_data_known_h=demod(sym_known_h,M,method).';
        BER_known_h_tmp=BER_known_h_tmp+sum(abs(data - dec_data_known_h) ~= 0); %误码率
                       
        %2.传统时域LS信道估计和解调误差        
        for p=1:length(pilot_spacing)
            pilot_interval=pilot_spacing(p); %导频间隔
            Np=Nsym/pilot_interval;%导频数量
            %--------------------------------------------------------------------------
            %%2.基于导频的信道估计和分开解调
            [h_p,h_est_LS,demod_data_LS]=Conventional_est(Y_FFT,pilot_interval,Nsym,Nfft,M,Np,tmp);

            MSE_h_LS_tmp(p)=MSE_h_LS_tmp(p)+cal_mse(h_est_LS,h_real);%信道估计误差
            X_est_LS=[];
            for n=1:Nsym
                X_est_LS=[X_est_LS;X_detection(h_est_LS(n),Y_FFT(:,n),SNR)];  %符号检测
            end
            MSE_phase_LS_tmp(p)=MSE_phase_LS_tmp(p)+mean(abs((angle(X_est_LS).*180/pi).'-data_phase));
            dec_data_LS=demod(X_est_LS,M,method).';
            BER_LS_tmp(p)=BER_LS_tmp(p)+sum(abs(data - dec_data_LS) ~= 0); %误码率   
            
            %4.传统时域MMSE信道估计和解调误差
            Rhh =h_real*h_real';
            W = Rhh/(Rhh+(1/sigma)*eye(Nsym));
            h_est_MMSE = W*h_est_LS;
            MSE_h_MMSE_tmp(p)=MSE_h_MMSE_tmp(p)+cal_mse(h_est_MMSE,h_real);%信道估计误差
            X_est_MMSE=[];
            for n=1:Nsym
                X_est_MMSE=[X_est_MMSE;X_detection(h_est_MMSE(n),Y_FFT(:,n),SNR)];%均衡
            end
            MSE_phase_MMSE_tmp=MSE_phase_MMSE_tmp+mean(abs((angle(X_est_MMSE).*180/pi).'-data_phase));
            dec_data_MMSE=demod(X_est_MMSE,M,'psk').';
            BER_MMSE_tmp=BER_MMSE_tmp+sum(abs(data - dec_data_MMSE) ~= 0); %误码率
        end %导频间隔的循环

        if(mod(frm_cnt,(sta_num/10))==0)
            disp(['fd=',int2str(fd(p)),'Hz, ','SNR=',int2str(SNR),'dB, ',int2str(frm_cnt/sta_num*100),'% Completed!']);
        end

    end%仿真次数  
    
    %-----------------------计算蒙特卡洛结果--------------------------
    %%1. 联合估计的信道估计误差、误码率、相位差
    BER_joint(snr,p,:)= ber_tmp/(num_bit_data*sta_num);
    MSE_h_joint(snr,p,:)=MSE_h_tmp/(Nsym*sta_num);
    MSE_phase_joint(snr,p,:)=MSE_phase_tmp/(Nsym*sta_num);

    %%1. 联合估计+卡尔曼
    MSE_h_kalman(snr,p)=sum(MSE_h_kalman_tmp)/(Nsym*sta_num);
    MSE_phase_kalman(snr,p)=sum(MSE_phase_kalman_tmp)/(Nsym*sta_num);
    BER_kalman(snr,p)=sum(BER_kalman_tmp)/(num_bit_data*sta_num);
    
    %%2. LS估计的信道估计误差、误码率、相位差
    MSE_h_LS(snr,p,:)=MSE_h_LS_tmp/sta_num;
    MSE_phase_LS(snr,p,:)=MSE_phase_LS_tmp/sta_num;
    BER_LS(snr,p,:)=BER_LS_tmp/(num_bit_data*sta_num);    
    
    %%3. 已知真实信道的误码率、相位差
    MSE_phase_known_h(snr,p)=MSE_phase_known_h_tmp/sta_num;
    BER_known_h(snr,p)=BER_known_h_tmp/(num_bit_data*sta_num);
    
    %%4. MMSE估计的信道估计误差、误码率、相位差
    MSE_h_MMSE(snr,p,:)=MSE_h_MMSE_tmp/sta_num;
    MSE_phase_MMSE(snr,p,:)=MSE_phase_MMSE_tmp/sta_num;
    BER_MMSE(snr,p,:)=BER_MMSE_tmp/(num_bit_data*sta_num);  
end%SNR的循环
end%fd的循环

save h.mat
%联合估计
save('Joint.mat','MSE_h_joint','BER_joint','MSE_phase_joint');
%加卡尔曼
save('kalman.mat','MSE_h_kalman','BER_kalman','MSE_phase_kalman');
%LS估计
save('LS.mat','MSE_h_LS','BER_LS','MSE_phase_LS');
%MMSE估计
save('MMSE.mat','MSE_h_MMSE','BER_MMSE','MSE_phase_MMSE');
%perfect CSI
save('Perfect_CSI.mat','BER_known_h','MSE_phase_known_h');



