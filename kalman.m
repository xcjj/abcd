function X = kalman(A,H_est,csi_length)

    %A=h_est(t,1)./h_est(t-1,1);
    A=h(Nsym_preamble+n)./h(Nsym_preamble+n-1);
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
        