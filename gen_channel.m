%函数功能为产生时变多径信道
function h=gen_channel(fd,ts,index,Ns)

x=ones(1,Ns);
tau=[0,50,120,200,230,500,1600,2300,5000]/(10^9); 
pdb=[-1.0,-1.0,-1.0,0,0,0,-3.0,-5.0,-7.0];%ETU300Hz信道参数
chan_len=length(tau);
chan=rayleighchan(ts,fd,tau,pdb);
%chan = stdchan(ts,fd, ['hiperlan2' 'E']);
chan.ResetBeforefiltering=0;
h=filter(chan,x);
h=h(index).';

% [h,~] = Jakes_Flat(OFDM,NrTime);
%         h=abs(h);
%         h=h./norm(h,'inf');

% t0= 0;
% E0=1;
% phi_N=0;
% N0=8;                  % As suggested by Jakes 
% N=4*N0+2;             % an accurate approximation              
% wd=2*pi*fd;           % Maximum doppler frequency[rad]
% t = t0+[0:Ns-1]*ts; 
% tf = t(end)+Ts; %最终时间
% coswt = [sqrt(2)*cos(wd*t); 2*cos(wd*cos(2*pi/N*[1:N0]')*t)]; % 侥 (2.32)
% h = E0/sqrt(2*N0+1)*exp(1j*[phi_N pi/(N0+1)*[1:N0]])*coswt; %侥 (2.29) with (2.30),(2.31), and (2.32)
% %index=sort(randperm(Ns,NrTime));
% %index=1:NrTime;
% h=h(index).';

