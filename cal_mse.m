%%函数功能为计算信道估计结果的NMSE

function output=cal_mse(x_real,x_est)
delta_x = x_real-x_est;
%output=sum(abs(delta_x.^2))./(sum(abs(x_real.^2)));
output=norm(delta_x,2)./norm(x_real,2);
