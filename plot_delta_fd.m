%%画信道估计增益随时变性变化图
%FIG.7
close all
clear all;clc
load Joint.mat
load kalman.mat

% ========================画图============================
%画图配色
[all_themes, all_colors] = GetColors();

SNR_dB = -10:2:20;
fd=[50 100 200 400 600 800 1000]; %Jakes信道
fc=2.7e9;
v=3.6*fd.*3e8/fc
Nsym=100;
Nfft=256;
n_iter=1:5;

%%---------------------------------------------------------
%先固定fd：1表示fd=100
for snr=1:length(SNR_dB)
    for i=1:length(fd)
        BER_1(snr,i)=10*log10(BER_joint(snr,i,1))-10*log10(BER_joint(snr,i,3));
        MSE_phase_1(snr,i)=MSE_phase_joint(snr,i)/180*pi;
        MSE_h_1(snr,i)=10*log10(MSE_h_joint(snr,i,1))-10*log10(MSE_h_joint(snr,i,3));
        MSE_h_2(snr,i)=MSE_h_joint(snr,i,1)-MSE_h_joint(snr,i,3);
        
        MSE_h_kalman_1(snr,i)=10*log10(MSE_h_joint(snr,i,1))-10*log10(MSE_h_kalman(snr,i));
        MSE_h_kalman_2(snr,i)=MSE_h_joint(snr,i,3)-MSE_h_kalman(snr,i);
        BER_kalman_1(snr,i)=10*log10(BER_joint(snr,i,5))-10*log10(BER_kalman(snr,i));
        MSE_phase_kalman_1(snr,i)=MSE_phase_kalman(snr,i);
    end
end   
%画迭代次数-snr
snr_index=6:1:length(SNR_dB);
snr=SNR_dB(snr_index);
figure()
plot(snr,MSE_h_1(snr_index,1),'-+','Color',all_themes{1}(1,:),'LineWidth',2);
hold on
plot(snr,MSE_h_1(snr_index,2),'-*','Color',all_themes{1}(2,:),'LineWidth',2);
hold on
plot(snr,MSE_h_1(snr_index,3),'-o','Color',all_themes{1}(3,:),'LineWidth',2);
hold on
plot(snr,MSE_h_1(snr_index,4),'-v','Color',all_themes{1}(4,:),'LineWidth',2);
hold on
plot(snr,MSE_h_1(snr_index,5),'-s','Color',all_themes{1}(5,:),'LineWidth',2);
% hold on
% plot(snr,MSE_h_1(snr_index,6),'->','Color',all_themes{1}(6,:),'LineWidth',2);
hold on
plot(snr,MSE_h_kalman_1(snr_index,2),'-.*','Color',all_themes{1}(2,:),'LineWidth',2);
hold on
plot(snr,MSE_h_kalman_1(snr_index,3),'-.o','Color',all_themes{1}(3,:),'LineWidth',2);
hold on
plot(snr,MSE_h_kalman_1(snr_index,4),'-.v','Color',all_themes{1}(4,:),'LineWidth',2);
hold on
plot(snr,MSE_h_kalman_1(snr_index,5),'-.s','Color',all_themes{1}(5,:),'LineWidth',2);
grid on
title('Channel estimation performance enhance');
xlabel('SNR(dB)');
ylabel('NMSE Gain(dB)');
legend('v=20km/h','v=40km/h','v=80km/h','v=160km/h','v=240km/h'...
    ,'v=40km/h,with kalman','v=80km/hz,with kalman','v=160km/h,with kalman','v=240km/h,with kalman');
    
snr_index=1:1:13;
snr=SNR_dB(snr_index);
figure()
plot(snr,BER_1(snr_index,1),'-+','Color',all_themes{1}(1,:),'LineWidth',2);
hold on
plot(snr,BER_1(snr_index,2),'-*','Color',all_themes{1}(2,:),'LineWidth',2);
hold on
plot(snr,BER_1(snr_index,3),'-o','Color',all_themes{1}(3,:),'LineWidth',2);
hold on
plot(snr,BER_1(snr_index,4),'-v','Color',all_themes{1}(4,:),'LineWidth',2);
hold on
plot(snr,BER_1(snr_index,5),'-s','Color',all_themes{1}(5,:),'LineWidth',2);
% hold on
% plot(snr,BER_kalman_1(snr_index,1),'--+','Color',all_themes{1}(1,:),'LineWidth',2);
% hold on
% plot(snr,BER_kalman_1(snr_index,2),'--*','Color',all_themes{1}(2,:),'LineWidth',2);
% hold on
% plot(snr,BER_kalman_1(snr_index,3),'--o','Color',all_themes{1}(3,:),'LineWidth',2);
% hold on
% plot(snr,BER_kalman_1(snr_index,4),'--v','Color',all_themes{1}(4,:),'LineWidth',2);
% hold on
% plot(snr,BER_kalman_1(snr_index,5),'--s','Color',all_themes{1}(5,:),'LineWidth',2);
grid on
title('BER');
xlabel('SNR(dB)');
ylabel('Bit error ratio');
legend('fd=50Hz','fd=100Hz','fd=200Hz','fd=400Hz','fd=800Hz',...
    'fd=50Hz,with kalman','fd=100Hz,with kalman','fd=200Hz,with kalman','fd=400Hz,with kalman','fd=800Hz,with kalman');
