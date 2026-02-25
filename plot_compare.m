% ========================画各种方法的对比图============================
%%FIG.8、FIG.9
close all
clear all;clc

load h.mat
load Joint.mat;%联合估计
load kalman.mat;%加卡尔曼
load LS.mat;%LS估计
load MMSE.mat;%MMSE估计
load Perfect_CSI.mat;%perfect CSI


SNR_dB =-20:5:20;
Nsym=100;
Nfft = 256;
n_iter=1:5;
num_bit_data = Nsym*log2(4)*Nfft;

snr=1:1:length(SNR_dB);

n=1:length(n_iter);
symbol=1:Nsym;
%---------------信道估计效果----------
figure()
semilogy(SNR_dB(snr),MSE_h_joint(snr,1),'b-+','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_h_joint(snr,2),'r-*','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_h_kalman(snr),'g-s','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_h_LS(snr,1),'m-v','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_h_LS(snr,2),'c->','LineWidth',1.5);
grid on
semilogy(SNR_dB(snr),MSE_h_MMSE(snr,1),'k-.','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_h_MMSE(snr,2),'y-o','LineWidth',1.5);
grid on
title('Channel estimation NMSE on data symbols');
xlabel('SNR(dB)');
ylabel('Normalized MSE of h');
legend('iter.0','iter.1','with kalman','LS,pilot spacing=5','LS,pilot spacing=10','MMSE,pilot spacing=5','MMSE,pilot spacing=10');


%%——————--通信效果性能提升-----------------
figure()
semilogy(SNR_dB(snr),BER_joint(snr,1),'b-+','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),BER_joint(snr,2),'r-*','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),BER_kalman(snr),'g-s','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),BER_LS(snr,1),'m-v','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),BER_LS(snr,2),'k-.','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),BER_MMSE(snr,1),'y-o','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),BER_known_h(snr),'c->','LineWidth',1.5);
grid on
title('Data demodulation, BER');
xlabel('SNR(dB)');
ylabel('Bit error ratio');
legend('iter.0','iter.1','with kalman','LS,pilot spacing=5','LS,pilot spacing=10','MMSE,pilot spacing=5','With perfect CSI');

figure()
semilogy(SNR_dB(snr),MSE_phase_joint(snr,1)/180*pi,'b-+','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_phase_joint(snr,2)/180*pi,'r-*','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_phase_kalman(snr)/180*pi,'g-s','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_phase_LS(snr,1)/180*pi,'m-v','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_phase_LS(snr,2)/180*pi,'k-.','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_phase_MMSE(snr,1)/180*pi,'y-o','LineWidth',1.5);
hold on
semilogy(SNR_dB(snr),MSE_phase_known_h(snr)/180*pi,'c->','LineWidth',1.5);
%set(gca,'YTick',0:pi/8:pi);
%set(gca,'YTicklabel',{'\pi','3\pi/4','\pi/2','\pi/4','0'});
set(gca,'YTicklabel',{'\pi/4','\pi/2','3\pi/4','\pi'})
grid on
title('Data demodulation, Bias of phase');
xlabel('SNR(dB)');
ylabel('Bias of phase of data');
legend('iter.0','iter.1','with kalman','LS,pilot spacing=5','LS,pilot spacing=10','MMSE,pilot spacing=5','With perfect CSI');