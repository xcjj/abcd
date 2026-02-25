%OFDM接收函数
function Y_FFT=OFDM_RX(channel_output,Ncp,Nfft,Nsym)

% =======================串并变换===========================
%Add_noise_data_temp=reshape(Add_noise_data,Nfft,Nsym);

% =======================去循环前缀==========================
DeleteCPdata_out=Delete_CP(channel_output,Ncp);

% =========================FFT==============================
Y_FFT=fft(DeleteCPdata_out,Nfft)/sqrt(Nfft);
