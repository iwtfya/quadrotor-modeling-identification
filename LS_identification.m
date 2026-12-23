
%% 四旋翼三个姿态通道：最小二乘法参数辨识
clc;
clear;
close all;

%% 1. 读取前面生成的仿真数据
load('quadrotor_simulation_data.mat');

Ts = simulation_data.Ts;
tau = simulation_data.tau;
omega = simulation_data.omega;

% 三个通道的名称
axis_name = {'横滚', '俯仰', '偏航'};

% 存放辨识结果
theta_est = zeros(2,3);
J_est = zeros(1,3);
b_est = zeros(1,3);
RMSE = zeros(1,3);

%% 2. 对三个通道分别进行最小二乘辨识
for axis = 1:3

    % 构造输出数据 Y
    % 当前时刻角速度的下一时刻值
    Y = omega(axis,2:end)';

    % 构造回归矩阵 Phi
    % 第一列：当前时刻角速度
    % 第二列：当前时刻控制力矩
    Phi = [omega(axis,1:end-1)', ...
           tau(axis,1:end-1)'];

    % 最小二乘法求解
    % theta = [alpha; beta]
    theta = Phi \ Y;

    alpha_est = theta(1);
    beta_est = theta(2);

    % 根据离散参数反算物理参数
    b_est(axis) = (1-alpha_est)/beta_est;

    J_est(axis) = -b_est(axis)*Ts/log(alpha_est);

    % 计算一步预测输出及RMSE
    Y_predict = Phi*theta;
    RMSE(axis) = sqrt(mean((Y-Y_predict).^2));

    % 保存辨识参数
    theta_est(:,axis) = theta;

end

%% 3. 显示辨识结果
fprintf('\n========== 最小二乘法辨识结果 ==========\n');

fprintf('\n');
fprintf('%-8s %-12s %-12s %-12s %-12s\n', ...
    '通道', 'alpha', 'beta', 'J估计', 'b估计');

for axis = 1:3
    fprintf('%-8s %-12.6f %-12.6f %-12.6f %-12.6f\n', ...
        axis_name{axis}, ...
        theta_est(1,axis), ...
        theta_est(2,axis), ...
        J_est(axis), ...
        b_est(axis));
end

fprintf('\n========== 一步预测RMSE ==========\n');

for axis = 1:3
    fprintf('%s通道 RMSE = %.10f rad/s\n', ...
        axis_name{axis}, RMSE(axis));
end

%% 4. 与仿真设定的真实参数比较
J_true = simulation_data.J;
b_true = simulation_data.b;

fprintf('\n========== 真实参数与辨识参数对比 ==========\n');

for axis = 1:3
    fprintf('\n%s通道：\n',axis_name{axis});

    fprintf('转动惯量：真实值 = %.6f，辨识值 = %.6f\n', ...
        J_true(axis), J_est(axis));

    fprintf('阻尼系数：真实值 = %.6f，辨识值 = %.6f\n', ...
        b_true(axis), b_est(axis));
end

%% 5. 计算相对误差
J_error = abs((J_est-J_true)./J_true)*100;
b_error = abs((b_est-b_true)./b_true)*100;

fprintf('\n========== 参数相对误差 ==========\n');

for axis = 1:3
    fprintf('%s：J误差 = %.6f%%，b误差 = %.6f%%\n', ...
        axis_name{axis}, J_error(axis), b_error(axis));
end

%% 6. 绘制真实角速度与模型预测角速度对比
figure('Name','LS模型预测结果');

for axis = 1:3

    Phi = [omega(axis,1:end-1)', ...
           tau(axis,1:end-1)'];

    Y_predict = Phi*theta_est(:,axis);

    subplot(3,1,axis);

    plot(simulation_data.t(2:end), ...
         omega(axis,2:end), 'b', 'LineWidth',1.2);

    hold on;

    plot(simulation_data.t(2:end), ...
         Y_predict, 'r--', 'LineWidth',1.2);

    grid on;

    ylabel('角速度 (rad/s)');
    title([axis_name{axis}, '通道模型预测对比']);

    legend('仿真数据','LS模型预测');

end

xlabel('时间 (s)');

%% 7. 保存辨识结果
LS_result.theta = theta_est;
LS_result.J_est = J_est;
LS_result.b_est = b_est;
LS_result.RMSE = RMSE;
LS_result.J_error = J_error;
LS_result.b_error = b_error;

save('LS_identification_result.mat','LS_result');

fprintf('\nLS辨识完成，结果已保存。\n');
