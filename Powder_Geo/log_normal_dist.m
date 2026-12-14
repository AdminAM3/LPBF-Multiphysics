% 参数设定：给定的平均值和标准差（单位：微米）
m = 35;      % 平均颗粒直径
s = 15;      % 标准差

% 计算对数正态分布的参数（mu_ln 和 sigma_ln为对数正态分布的底层正态分布参数）
sigma_ln = sqrt(log(1+(s/m)^2));
mu_ln = log(m) - 0.5*log(1+(s/m)^2);

% 定义区间边界：2.5到67.5微米，每5微米一档
edges = 7.5:5:57.5;      % 区间边界
centers = (edges(1:end-1) + edges(2:end)) / 2;  % 计算每个档的中心位置

% 计算每个区间的质量百分比（利用对数正态分布的累积分布函数 logncdf）
percents = zeros(1, length(edges)-1);
for i = 1:length(edges)-1
    percents(i) = (logncdf(edges(i+1), mu_ln, sigma_ln) - logncdf(edges(i), mu_ln, sigma_ln)) * 100;
end
percents = percents * 100 / sum(percents);  % 保证总和为100%

% 输出各档的质量百分比
disp('各档（以微米为单位）的颗粒中心及对应质量百分比：');
T = table(centers', percents', 'VariableNames', {'BinCenter','Percentage'});
disp(T);

% 绘制质量分布直方图
figure;
bar(centers, percents, 'FaceColor', [0.2, 0.6, 0.8]);
xlabel('颗粒直径（微米）');
ylabel('百分比 (%)');
title('粉末颗粒尺寸质量分布直方图');
grid on;

% 将质量分布转换为颗粒数目分布
% 对于球形颗粒，质量与体积（直径的立方）成正比
w = percents / 100;  % 质量分数（小数形式）
N_weight = w ./ (centers.^3);  % 未归一化的颗粒数目权重
N_fraction = N_weight / sum(N_weight);  % 归一化后的颗粒数目分布
number_percentage = N_fraction * 100;  % 转换为百分比

% 输出颗粒数目分布结果
T2 = table(centers', percents', number_percentage', ...
    'VariableNames', {'BinCenter_micron','MassFractionPercent','NumberFractionPercent'});
disp('各档的颗粒直径中心、质量分数和对应的颗粒数目百分比：');
disp(T2);

% 绘制颗粒数目分布直方图
figure;
bar(centers, number_percentage, 'FaceColor', [0.8, 0.4, 0.4]);
xlabel('颗粒直径中心（微米）');
ylabel('颗粒数目百分比 (%)');
title('粉末颗粒数目分布直方图');
grid on;
