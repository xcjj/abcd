%-------------------------------------------------------------
%传统OFDM发射信号生成：X_OFDM_gen
function [msgint,ofdm,Xp,loc] = X_OFDM_gen() 

     PRM %参数
%      data= randi([0,1],1,num_bit);%包括导频和data
%      qam_data_tx = qammod(reshape(data,log2(M),[]),M,'InputType','bit','UnitAveragePower',true);
%      % parallalize qam data for collective ifft
%      par_data = reshape(qam_data_tx.', Nfft,1).';
%      
%      % Pilot Insertion - Comb Type Arrangement（导频插入-梳状排列）
%      counter = 0; 
%      loc = []; %pilot location
%      Xp=[];
%      for i=1:Nfft
%          if mod(i,Nps)==1 %Nps为导频间隔
%              Xp=[Xp par_data(i)]; %把导频放到相应的子载波上
%              loc=[loc i]; 
%              counter = counter+1;
%          end
%      end
%      X=par_data;
% %      
%-----------------------导频生成-----------------------
%     % M - QAM - Modulation Scheme 
     %M=4; %相当于QPSK
     hmod = modem.qammod('M',M, 'SymbolOrder','gray');
     Es=1; 
     A=sqrt(3/2/(M-1)*Es); % Signal energy and QAM normalization factor!!
     
     %Xp = randi([0,M-1],1,Np);
     Xp = 2*(randn(1,Np)>0)-1; % Pilot sequence generation:先把随机序列变成0,1序列，再把0,1序列变成双极性
     %msgint=randi(1,Nfft-Np,M); % Data bit generation      （1行*(Nfft-Np)列随机整数，每个随机整数属于[0,M-1]）
     msgint=randi([0,M-1],1,Nfft-Np);
     dat_ser = A*modulate(hmod,msgint);     %只针对实数进行调制

     % serial to parllel conversion  （串行到并行的转换）!!
     dat_par=dat_ser.';

     % Pilot Insertion - Comb Type Arrangement（导频插入-梳状排列）
     counter = 0; 
     loc = []; %pilot location
     for i=1:Nfft
         if mod(i,Nps)==1 %Nps为导频间隔
             X(i)=Xp(floor(i/Nps)+1); %把导频放到相应的子载波上
             loc=[loc i]; 
             counter = counter+1;
         else
             X(i) = dat_par(i-counter);%把导频之外的信息比特放到其他子载波上
         end
     end
     
     % inverse discret Fourier transform (IFFT)
     X_ifft=ifft(X,Nfft);
     
     % Adding Cyclic Prefix - Guard interval加循环前缀
     guard=X_ifft(:,end-N_CP+1:end); % this is the Cyclic Prefix part to be appended.！循环前缀
     ofdm_par=[guard X_ifft]; 

     % parallel to serial - Generation of the OFDM Signal 
     %ofdm=ofdm_par.';%输入符号x%加上循环前缀后的发射信号
    ofdm=ofdm_par;