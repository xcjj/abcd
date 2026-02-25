%%函数功能为传统基于周期性导频的信道估计方法及插值

function [h_p,h_est_LS,OFDMdemodulationdata_out_2]=Conventional_est(Y_FFT,pilot_interval,Nsym,Nfft,M,Np,data_mod)
pilot_loc=[1:pilot_interval:Nsym]; 
pilot_seq=data_mod(:,pilot_loc);
% =======================取出导频H==========================
%[Deletepilot_Data,Hp]=Get_pilot(Y_FFT,pilot_interval,Nsym);  %Hp=Y_pilot
Hp=Y_FFT(:,pilot_loc);
% Y_FFT(:,pilot_loc)=[];
% Deletepilot_Data=Y_FFT;

ce_method=1;%LS
[estimation_output h_LS]=Channel_estimation(ce_method,Y_FFT,pilot_seq,Hp,Np,pilot_interval);
h_p_1=h_LS(1,:);
for kk=1:Np
    h_p(kk)=mean(h_LS(:,kk));
end

%得到基于导频的信道估计并插值
h_est_LS = interp1(pilot_loc,h_p,(1:Nsym),'spline');
h_est_LS=h_est_LS.';
h_p=h_p.';

num_bit=Nfft*Nsym*M;  
OFDMdemodulationdata_out_2=reshape(estimation_output,1,num_bit/M);
