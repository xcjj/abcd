%%--------------解调和符号判决----------------
% ML DETECTION-基于ML的判决
function dec_data = demodulation(est_freq_response,F_REC_SIG_NO_CP,FFT_len)

    QPSK_SYM = [1+1i 1-1i -1+1i -1-1i].*sqrt(0.5);
    QPSK_SYM1 = QPSK_SYM(1)*ones(1,FFT_len);
    QPSK_SYM2 = QPSK_SYM(2)*ones(1,FFT_len);
    QPSK_SYM3 = QPSK_SYM(3)*ones(1,FFT_len);
    QPSK_SYM4 = QPSK_SYM(4)*ones(1,FFT_len);
    DIST = zeros(4,FFT_len);
    DIST(1,:)=(abs(F_REC_SIG_NO_CP - est_freq_response.*QPSK_SYM1)).^2; 
    DIST(2,:)=(abs(F_REC_SIG_NO_CP - est_freq_response.*QPSK_SYM2)).^2;
    DIST(3,:)=(abs(F_REC_SIG_NO_CP - est_freq_response.*QPSK_SYM3)).^2;
    DIST(4,:)=(abs(F_REC_SIG_NO_CP - est_freq_response.*QPSK_SYM4)).^2; 
    
    % COMPARING EUCLIDEAN DISTANCE（计算欧几里得距离）
    [~,INDICES] = min(DIST,[],1);
    
    % MAPPING INDICES TO QPSK SYMBOLS：解映射
    DEC_QPSK_MAP_SYM = QPSK_SYM(INDICES);
    
    % DEMAPPING QPSK SYMBOLS TO BITS
    num_bit=1024;
    dec_data = zeros(1,num_bit);
    dec_data(1:2:end) = real(DEC_QPSK_MAP_SYM)<0;
    dec_data(2:2:end) = imag(DEC_QPSK_MAP_SYM)<0;
    %解调后的数据为dec_data