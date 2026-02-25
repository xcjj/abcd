% 传统OFDM（周期性导频结构）的参数设计
% -----------PARAMETERS---------
Nfft=512; 
num_bit=1024;
N_CP=Nfft/4; % Ng=Nfft/4 ,循环前缀cp的长度
Nofdm=Nfft+N_CP; % 一个ofdm符号的比特数，Nofdm=Nfft+Ng,Ng是cp的长度
Nps=4; % Pilot Spacing导频间隔
Np=Nfft/Nps; %Number of pilots per OFDM symbol每个OFDM符号的导频数
Nbps=4;
itr=10;%不是迭代，而是加权平均
Nsym=100;%符号序列长度
M=4;