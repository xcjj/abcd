%函数功能为：去CP
function output=Delete_CP(input,cp_length)

%输入：cp_length是循环前缀的长度
%输出：output为去循环前缀得到的矩阵
[m,n]=size(input);
output=zeros(m-cp_length,n);%128*1200
for j=1:n
    output(1:(m-cp_length),j)=input((cp_length+1):m,j);
end
end