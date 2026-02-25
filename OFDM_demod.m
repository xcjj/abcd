function [demod_data] = OFDM_demod(Y,H)
PRM
      X_mod_r=Y./H;
      tmp=[];
      for ii=1:Nfft
         if mod(ii,Nps)==1 %Nps为导频间隔
             X_mod_r(ii)=0; %删除导频
         else
             tmp=[tmp X_mod_r(ii)];
         end
      end
      data_demod=tmp;
      demod_data = qamdemod(data_demod,M,'gray');

