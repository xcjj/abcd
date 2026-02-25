%qpsk 相关接收机
%data_in,接收机解调和FFT后的星座符号，复数信号
%data_outI,data_outQ,为QPSK解调后的到的两路输出
function[data_outI,data_outQ]=qpsk_demodulation(data_in)
data_outI=(1-sign(real(data_in)))/2;
data_outQ=(1-sign(imag(data_in)))/2;