
%% 四旋翼姿态通道：RLS与FF-RLS参数跟踪实验
clc;
clear;
close all;

%% 1. 读取原始控制力矩数据
load('quadrotor_simulation_data.mat');

Ts = simulation_data.Ts;
t = simulation_data.t;
tau = simulation_data.tau;

N = length(t);

%% 2. 设置参数变化工况
% 10秒时横滚转动惯量发生变化
change_time = 10;

J_before = [0.025, 0.025, 0.045];
J_after  = [0.040, 0.025, 0.045];

% 阻尼系数保持不变
b = [0.008, 0.008, 0.012];

% 生成真实参数随时间变化的记录
J_true = zeros(3,N);

for k = 1:N
    if t(k) < change_time
        J_true(:,k) = J_before';
    else
        J_true(:,k) = J_after';
    end
end

%% 3. 根据时变动力学模型生成角速度数据
omega = zeros(3,N);

for k = 1:N-1

    for axis = 1:3

        J_current = J_true(axis,k);
        b_current = b(axis);

        alpha = exp(-b_current/J_current*Ts);
        beta = (1-alpha)/b_current;

        omega(axis,k+1) = alpha*omega(axis,k) ...
                        + beta*tau(axis,k);

    end
end

%% 4. 设置RLS算法参数
lambda_RLS = 1.0;
lambda_FFRLS = 0.98;

P0 = 1000*eye(2);

% 参数向量：[alpha; beta]
theta_RLS = zeros(2,3);
theta_FFRLS = zeros(2,3);

theta_RLS_history = zeros(2,3,N);
theta_FFRLS_history = zeros(2,3,N);

%% 5. 三个通道分别进行递推辨识
for axis = 1:3

    P_RLS = P0;
    P_FFRLS = P0;

    theta1 = [0;0];
    theta2 = [0;0];

    for k = 1:N-1

        % 构造回归向量
        phi = [omega(axis,k); tau(axis,k)];

        % 当前输出
        y = omega(axis,k+1);

        %% 传统RLS
        K1 = P_RLS*phi / ...
            (lambda_RLS + phi'*P_RLS*phi);

        error1 = y - phi'*theta1;

        theta1 = theta1 + K1*error1;

        P_RLS = (P_RLS - K1*phi'*P_RLS) ...
                /lambda_RLS;

        %% 带遗忘因子的RLS
        K2 = P_FFRLS*phi / ...
            (lambda_FFRLS + phi'*P_FFRLS*phi);

        error2 = y - phi'*theta2;

        theta2 = theta2 + K2*error2;

        P_FFRLS = (P_FFRLS - K2*phi'*P_FFRLS) ...
                  /lambda_FFRLS;

        %% 保存每个采样时刻的参数估计
        theta_RLS_history(:,axis,k+1) = theta1;
        theta_FFRLS_history(:,axis,k+1) = theta2;

    end

end

%% 6. 将离散参数转换为物理参数
J_RLS = nan(3,N);
J_FFRLS = nan(3,N);

b_RLS = nan(3,N);
b_FFRLS = nan(3,N);

for axis = 1:3

    for k = 2:N

        % 传统RLS
        alpha1 = theta_RLS_history(1,axis,k);
        beta1 = theta_RLS_history(2,axis,k);

        if alpha1 > 0 && alpha1 < 1 && beta1 > 0
            b_RLS(axis,k) = (1-alpha1)/beta1;
            J_RLS(axis,k) = ...
                -b_RLS(axis,k)*Ts/log(alpha1);
        end

        % FF-RLS
        alpha2 = theta_FFRLS_history(1,axis,k);
        beta2 = theta_FFRLS_history(2,axis,k);

        if alpha2 > 0 && alpha2 < 1 && beta2 > 0
            b_FFRLS(axis,k) = (1-alpha2)/beta2;
            J_FFRLS(axis,k) = ...
                -b_FFRLS(axis,k)*Ts/log(alpha2);
        end

    end

end

%% 7. 使用全部数据进行一次批量LS辨识，作为静态对照
J_LS = zeros(1,3);

for axis = 1:3

    Phi = [omega(axis,1:end-1)', ...
           tau(axis,1:end-1)'];

    Y = omega(axis,2:end)';

    theta = Phi\Y;

    alpha = theta(1);
    beta = theta(2);

    b_temp = (1-alpha)/beta;
    J_LS(axis) = -b_temp*Ts/log(alpha);

end

%% 8. 绘制三个通道的参数跟踪结果
axis_name = {'横滚','俯仰','偏航'};

figure('Name','RLS与FF-RLS参数跟踪对比');

for axis = 1:3

    subplot(3,1,axis);

    plot(t,J_true(axis,:), 'k-', ...
        'LineWidth',1.8);
    hold on;

    plot(t,J_RLS(axis,:), 'b--', ...
        'LineWidth',1.1);

    plot(t,J_FFRLS(axis,:), 'r-', ...
        'LineWidth',1.1);

    yline(J_LS(axis),'m:', ...
        'LineWidth',1.2);

    xline(change_time,'k:', ...
        '参数变化时刻');

    grid on;

    ylabel('J (kg·m^2)');
    title([axis_name{axis},'通道转动惯量估计']);

    legend('真实参数','传统RLS','FF-RLS', ...
        '批量LS','Location','best');

end

xlabel('时间 (s)');

%% 9. 保存实验数据和辨识结果
FF_RLS_result.t = t;
FF_RLS_result.J_true = J_true;
FF_RLS_result.J_RLS = J_RLS;
FF_RLS_result.J_FFRLS = J_FFRLS;
FF_RLS_result.J_LS = J_LS;
FF_RLS_result.theta_RLS = theta_RLS_history;
FF_RLS_result.theta_FFRLS = theta_FFRLS_history;

save('FF_RLS_simulation_result.mat','FF_RLS_result');

fprintf('\n========== 参数突变实验完成 ==========\n');
fprintf('横滚转动惯量：%.3f -> %.3f kg*m^2\n', ...
    J_before(1),J_after(1));
fprintf('参数变化时刻：%.1f s\n',change_time);
fprintf('传统RLS遗忘因子：%.3f\n',lambda_RLS);
fprintf('FF-RLS遗忘因子：%.3f\n',lambda_FFRLS);
fprintf('批量LS横滚转动惯量估计值：%.6f\n',J_LS(1));
