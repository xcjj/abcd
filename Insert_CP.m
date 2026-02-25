%函数功能为ofdm符号插入循环前缀(频域）
function output=Insert_CP(input,cp_length)
%cp_length为循环前缀的长度
%input为加入导频后得到的矩阵
%output为加入CP后得到的矩阵

[m,n]=size(input);
output=zeros(m+cp_length,n);
%以下循环为给各列插入循环前缀
%截取符号后面一部分作为CP
for j=1:n
    output(1:cp_length,j)=input((m-cp_length+1):m,j);
    output((cp_length+1):(m+cp_length),j)=input(:,j);
end
end