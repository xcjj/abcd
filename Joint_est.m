%%信道估计&解调迭代算法
%%加上基于卡尔曼滤波的数据辅助的信道跟踪算法
function [MSE_phase,BER_num,BER,h_est,h_kalman,MSE_h] = Joint_est(SNR,Y_FFT,Nfft,Nsym,M,n_iter,h_est_0,h,data_phase,data,Nsym_preamble)
    data_loc=1:log2(M)*Nfft;
    data_loc_phase=1:Nfft;
    h_real=h((Nsym_preamble+1):end);
    
    %%卡尔曼滤波初始化
    t=2;
    X=zeros(Nfft,Nsym);
    P=zeros(Nfft,Nsym);
    X(:,1)=h_est_0;%h_est(1,length(n_iter)); %目标状态向量
    P(:,1)=10e-4;   %第一步预测的状态协方差矩阵
    R=1e-4; %观测噪声方差
    Q=1e-4; %噪声协方差
    
    for n=1:Nsym
         Y_data(:,n)=Y_FFT(:,n);%第n个数据的接收信号
         h_est(1,1)=h_est_0;

         for i=1:length(n_iter)
            MSE_h(n,i)=cal_mse(h_est(n,i),h_real(n));%信道估计误差
            
            %%-------------------解调------------------------------
            X_est = X_detection(h_est(n,i),Y_data(:,n),SNR);%MMSE符号检测
            phase=angle(X_est).*180/pi; %判决后的符号相位
            MSE_phase(n,i)=mean(abs(phase.'-data_phase(data_loc_phase)));
            dec_data=demod(X_est,M,'psk').';
            [BER_num(n,i),BER(n,i)] = biterr(data(data_loc_phase),dec_data); %误码率

            %%----------------利用解调后的数据当成导频再次计算信道估计-----------
            [h_next signal_next]= ML_ALG(dec_data,Y_data(:,n),M,'psk');
            h_est(n,(i+1))=h_next;%信道估计值传递
           
        end %迭代次数的循环

        data_loc=data_loc+log2(M)*Nfft;
        data_loc_phase=data_loc_phase+Nfft;
        h_est((n+1),1)=h_est(n,length(n_iter));

        %%------------------------算法2：数据辅助的信道跟踪--------------------------
        %%卡尔曼滤波
        A=h_est(t,1)./h_est(t-1,1); %状态转移矩阵，每一时刻的初始估计是上一时刻传递过来的
        %A=h(Nsym_preamble+n)./h(Nsym_preamble+n-1);
        X(:,1)=h_est(1,length(n_iter));
        Z=Y_data(:,n); %获取观测量
        H=signal_next.'; %观测矩阵
        for k=1:Nfft
            %预测
            X_(k,t)=A*X(k,t-1);   %状态方程
            P_(k,t)=A*P(k,t-1)*A'+Q; %预测的协方差
            %更新校准
            K(k,t)=P_(k,t)*H(k)'/(H(k)*P_(k,t)*H(k)'+R); %卡尔曼增益
            X(k,t)=X_(k,t)+K(k,t)*(Z(k)-H(k)*X_(k,t)); %状态更新方程
            P(k,t)=(1-K(k,t)*H(k))*P_(k,t); %协方差更新方程
        end
        h_kalman(t)=mean(X(:,t));
        t=t+1;
        %X(:,t)=h_kalman(t);
     end %OFDM symbol的计数
    h_est((Nsym+1),:)=[];
    h_est(:,(length(n_iter)+1))=[];

    h_kalman=h_kalman(2:end).';
    