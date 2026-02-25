%%--------------信号检测：MMSE符号判决----------------
% MMSE DETECTION-基于MMSE的判决

function X_est = X_detection(H,y,SNR)
sigma=10^(SNR/10);
G_MMSE=inv(H'*H+sigma*eye(size(H)))*H';
X_est=G_MMSE*y;

    