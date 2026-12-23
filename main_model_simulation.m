
%% 四旋翼飞行器三个姿态通道动力学仿真
% 研究对象：横滚、俯仰、偏航
% 模型：J*w_dot + b*w = tau
% 注意：本程序生成的是数学模型仿真数据，不是真实飞行实验数据。

clc;
clear;
close all;

%% 1. 仿真基本参数
Ts = 0.01;                 % 采样时间，单位：s
T = 20;                    % 仿真总时间，单位：s
t = 0:Ts:T;                % 时间序列
N = length(t);

%% 2. 设置三个姿态通道的模型参数
% 转动惯量，单位：kg*m^2
Jx = 0.025;
Jy = 0.025;
Jz = 0.045;

% 等效旋转阻尼系数，单位：N*m*s/rad
bx = 0.008;
by = 0.008;
bz = 0.012;

% 将参数整理成向量，便于统一计算
J = [Jx, Jy, Jz];
b = [bx, by, bz];

%% 3. 计算离散模型系数
alpha = exp(-b ./ J * Ts);
beta = (1 - alpha) ./ b;

fprintf('三个姿态通道的离散模型系数：\n');
fprintf('横滚：alpha = %.6f, beta = %.6f\n', alpha(1), beta(1));
fprintf('俯仰：alpha = %.6f, beta = %.6f\n', alpha(2), beta(2));
fprintf('偏航：alpha = %.6f, beta = %.6f\n', alpha(3), beta(3));

%% 4. 生成三个通道的控制力矩输入
% 使用多频正弦组合，提供相对丰富的输入激励
tau_x = 0.010*sin(2*pi*0.35*t) ...
      + 0.005*sin(2*pi*0.80*t);

tau_y = 0.010*sin(2*pi*0.40*t) ...
      + 0.005*sin(2*pi*0.95*t);

tau_z = 0.012*sin(2*pi*0.30*t) ...
      + 0.006*sin(2*pi*0.70*t);

% 合并为 3×N 输入矩阵
tau = [tau_x; tau_y; tau_z];

%% 5. 初始化角速度状态
% p：横滚角速度
% q：俯仰角速度
% r：偏航角速度
omega = zeros(3, N);

% 初始角速度均为 0
omega(:,1) = [0; 0; 0];

%% 6. 根据离散动力学模型计算角速度响应
for k = 1:N-1
    for axis = 1:3
        omega(axis,k+1) = alpha(axis)*omega(axis,k) ...
                        + beta(axis)*tau(axis,k);
    end
end

% 提取三个通道的角速度
p = omega(1,:);
q = omega(2,:);
r = omega(3,:);

%% 7. 绘制控制力矩输入
figure('Name','三个姿态通道控制力矩输入');

subplot(3,1,1);
plot(t, tau_x, 'LineWidth', 1.2);
grid on;
ylabel('\tau_x (N·m)');
title('横滚通道控制力矩');

subplot(3,1,2);
plot(t, tau_y, 'LineWidth', 1.2);
grid on;
ylabel('\tau_y (N·m)');
title('俯仰通道控制力矩');

subplot(3,1,3);
plot(t, tau_z, 'LineWidth', 1.2);
grid on;
ylabel('\tau_z (N·m)');
xlabel('时间 (s)');
title('偏航通道控制力矩');

%% 8. 绘制三个姿态通道角速度响应
figure('Name','三个姿态通道角速度响应');

subplot(3,1,1);
plot(t, p, 'LineWidth', 1.2);
grid on;
ylabel('p (rad/s)');
title('横滚角速度响应');

subplot(3,1,2);
plot(t, q, 'LineWidth', 1.2);
grid on;
ylabel('q (rad/s)');
title('俯仰角速度响应');

subplot(3,1,3);
plot(t, r, 'LineWidth', 1.2);
grid on;
ylabel('r (rad/s)');
xlabel('时间 (s)');
title('偏航角速度响应');

%% 9. 保存仿真数据，供后续参数辨识使用
simulation_data.t = t;
simulation_data.Ts = Ts;
simulation_data.tau = tau;
simulation_data.omega = omega;
simulation_data.p = p;
simulation_data.q = q;
simulation_data.r = r;
simulation_data.J = J;
simulation_data.b = b;
simulation_data.alpha = alpha;
simulation_data.beta = beta;

save('quadrotor_simulation_data.mat', 'simulation_data');

fprintf('\n仿真完成！\n');
fprintf('数据已保存为 quadrotor_simulation_data.mat\n');
fprintf('仿真采样点数：%d\n', N);
