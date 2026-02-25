%%FIG4-6
close all
clear all;clc
load Joint.mat
load kalman.mat

% ========================画图============================
%画图配色
[all_themes, all_colors] = GetColors();

SNR_dB = -10:2:20;
fd=[50 100 200 400 600 800 1000]; 
Nsym=100;
Nfft=256;
n_iter=1:5;

n=1:length(n_iter);
symbol=1:Nsym;
fd_index=3;
%%---------------------------------------------------------
%先固定fd：1表示fd=100
for snr=1:length(SNR_dB)
    for i=1:length(n_iter)
        BER_1(snr,i)=BER_joint(snr,fd_index,i);
        MSE_phase_1(snr,i)=MSE_phase_joint(snr,fd_index,i)/180*pi;
        MSE_h_1(snr,i)=MSE_h_joint(snr,fd_index,i)./10;
        
    end
    MSE_h_kalman_1(snr)=MSE_h_kalman(snr,fd_index)./10;
    BER_kalman_1(snr)=BER_kalman(snr,fd_index);
    MSE_phase_kalman_1(snr)=MSE_phase_kalman(snr,fd_index);
end   
%画迭代次数-snr
snr_index=6:1:length(SNR_dB); %snr从0开始
snr=SNR_dB(snr_index);
figure()
semilogy(snr,MSE_h_1(snr_index,1),'-+','Color',all_themes{1}(1,:),'LineWidth',2);
hold on
semilogy(snr,MSE_h_1(snr_index,2),'-*','Color',all_themes{1}(2,:),'LineWidth',2);
hold on
semilogy(snr,MSE_h_1(snr_index,4),'-o','Color',all_themes{1}(3,:),'LineWidth',2);
hold on
semilogy(snr,MSE_h_1(snr_index,5),'-v','Color',all_themes{1}(4,:),'LineWidth',2);
hold on
semilogy(snr,MSE_h_kalman_1(snr_index),'-s','Color',all_themes{1}(5,:),'LineWidth',2);
grid on
title('Channel estimation NMSE');
xlabel('SNR(dB)');
ylabel('Normalized MSE of h');
legend('iter.0','iter.1','iter.3','iter.4','with kalman');

figure()
snr_index=6:1:length(SNR_dB);
snr=SNR_dB(snr_index);
semilogy(snr,BER_1(snr_index,1),'-+','Color',all_themes{1}(1,:),'LineWidth',2);
hold on
semilogy(snr,BER_1(snr_index,2),'-*','Color',all_themes{1}(2,:),'LineWidth',2);
hold on
semilogy(snr,BER_1(snr_index,4),'-o','Color',all_themes{1}(3,:),'LineWidth',2);
hold on
semilogy(snr,BER_1(snr_index,5),'-v','Color',all_themes{1}(4,:),'LineWidth',2);
hold on
semilogy(snr,BER_kalman_1(snr_index),'-s','Color',all_themes{1}(5,:),'LineWidth',2);
grid on
title('BER');
xlabel('SNR(dB)');
ylabel('Bit error ratio');
legend('iter.0','iter.1','iter.3','iter.4','with kalman');

figure()
semilogy(snr,MSE_phase_1(snr_index,1),'-+','Color',all_themes{1}(1,:),'LineWidth',2);
hold on
semilogy(snr,MSE_phase_1(snr_index,2),'-*','Color',all_themes{1}(2,:),'LineWidth',2);
hold on
semilogy(snr,MSE_phase_1(snr_index,4),'-o','Color',all_themes{1}(3,:),'LineWidth',2);
hold on
semilogy(snr,MSE_phase_1(snr_index,5),'-v','Color',all_themes{1}(4,:),'LineWidth',2);
hold on
semilogy(snr,MSE_phase_kalman_1(snr_index),'-s','Color',all_themes{1}(5,:),'LineWidth',2);
set(gca,'YTicklabel',{'\pi/4','\pi/2','3\pi/4','\pi'})
grid on
title('Error of phase of data');
xlabel('SNR(dB)');
ylabel('Error of phase of data ');
legend('iter.0','iter.1','iter.3','iter.4','with kalman');


%---------------------------------------------------------
%固定SNR：1表示SNR=10
