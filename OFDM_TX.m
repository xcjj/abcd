%%OFDM发射函数
function InsertCPdata_out=OFDM_TX(mod_symbols,cp_length,ifft_length,Nsym)
% =================串并转换==========================
mod_in=reshape(mod_symbols,ifft_length,Nsym); %串并变换

% ===================IFFT===========================
OFDMmoddata_out=ifft(mod_in,ifft_length)*sqrt(ifft_length);

% ==================加循环前缀==================
InsertCPdata_out=Insert_CP(OFDMmoddata_out,cp_length);

% % =================并串转换==========================
% [m,n] = size(InsertCPdata_out);
% Channel_input=reshape(InsertCPdata_out,1,m*n)