function[output]=P2SConverter(demodulationdata_outI,demodulationdata_outQ)
%将其转换为数据流output
[m,n]=size(demodulationdata_outI);
output=zeros(1,2*n);
for k=1:n
    output(2*k-1)=demodulationdata_outI(k);
    output(2*k)=demodulationdata_outQ(k);
end