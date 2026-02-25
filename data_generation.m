%% ---------------DATA GENERATION-------------------

%% ---------------QPSK modulation-------------------
% s1 = (1+1i)/sqrt(2);  % defining QPSK scheme
% s2 = (-1+1i)/sqrt(2);
% s3 = (-1-1i)/sqrt(2);
% s4 = (1-1i)/sqrt(2);
% s = [s1 s2 s3 s4];
 
%% PILOT DESIGN - ORTHOGONAL QPSK PILOTS (Sp)
%基于二进制码串生成IFFT矩阵Sd
function data_qpsk_ifft = data_generation(data)
%   data = randi([0 1],1,data_len);
    data_qpsk = 1-2*data(1:2:end)+1i*(1-2*data(2:2:end));
    % Avg. power of preamble part must be equal to avg. power of data part
    data_qpsk = sqrt(0.5)*data_qpsk; % (4) in paper
    data_qpsk_ifft = ifft(data_qpsk);
    