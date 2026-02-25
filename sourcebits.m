function sr=sourcebits(L)
%函数功能为产生二进制随机信号
%输入：L为要求信源数据长度
%输出：sr为0或1的随机bits
sr=randi([0 1],1,L);
end