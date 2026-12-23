
%% 不同遗忘因子对FF-RLS参数跟踪性能的影响
clc;
clear;
close all;

%% 1. 读取原始仿真输入
load('quadrotor_simulation_data.mat');

Ts = simulation_data.Ts;
t = simulation_data.t;
tau = simulation_data.tau;
N = length(t);

%% 2. 重新生成参数突变条件下的数据
J_before = [0.025, 0.025, 0.045];
J_after  = [0.040, 0.025, 0.045];
b = [0.008, 0.008, 0.012];

J_true = zeros(3,N);

for k = 1:N
    if t(k) < 10
        J_true(:,k) = J_before';
    else
        J_true(:,k) = J_after';
    end
end

omega = zeros(3,N);

for k = 1:N-1
    for axis = 1:3

        J_current = J_true(axis,k);

        alpha = exp(-b(axis)/J_current*Ts);
        beta = (1-alpha)/b(axis);

        omega(axis,k+1) = alpha*omega(axis,k) ...
                        + beta*tau(axis,k);
    end
end

%% 3. 设置不同遗忘因子
lambda_list = [1.000, 0.995, 0.980, 0.950];

num_lambda = length(lambda_list);

% 保存横滚通道转动惯量估计结果
J_est_all = nan(num_lambda,N);

%% 4. 对每个遗忘因子进行辨识
for m = 1:num_lambda

    lambda = lambda_list(m);

    P = 1000*eye(2);
    theta = [0;0];

    for k = 1:N-1

        phi = [omega(1,k);tau(1,k)];
        y = omega(1,k+1);

        K = P*phi/(lambda+phi'*P*phi);

        e = y-phi'*theta;

        theta = theta+K*e;

        P = (P-K*phi'*P)/lambda;

        alpha_est = theta(1);
        beta_est = theta(2);

        % 根据估计的离散参数反算转动惯量
        if alpha_est > 0 && alpha_est < 1 && beta_est > 0

            b_est = (1-alpha_est)/beta_est;

            J_est_all(m,k+1) = ...
                -b_est*Ts/log(alpha_est);

        end
    end

end

%% 5. 绘制参数跟踪曲线
figure('Name','不同遗忘因子参数跟踪对比');

plot(t,J_true(1,:),'k','LineWidth',2);
hold on;

plot(t,J_est_all(1,:),'b--','LineWidth',1.3);
plot(t,J_est_all(2,:),'r','LineWidth',1.3);
plot(t,J_est_all(3,:),'g','LineWidth',1.3);
plot(t,J_est_all(4,:),'m','LineWidth',1.3);

xline(10,'k:','参数变化时刻');

xlim([1,20]);
ylim([0.020,0.045]);

grid on;

xlabel('时间(s)');
ylabel('转动惯量(kg·m^2)');

title('不同遗忘因子下的横滚通道参数跟踪');

legend('真实参数','\lambda=1.000', ...
       '\lambda=0.995','\lambda=0.980', ...
       '\lambda=0.950','Location','best');

%% 6. 计算参数变化后的跟踪误差
fprintf('\n===== 不同遗忘因子的辨识结果 =====\n');

fprintf('遗忘因子    12秒估计值    20秒估计值    变化后RMSE\n');

% 只评价参数变化后的10~20秒
idx_after = (t >= 10 & t <= 20);

for m = 1:num_lambda

    [~,idx12] = min(abs(t-12));
    [~,idx20] = min(abs(t-20));

    values = J_est_all(m,idx_after);
    truth = J_true(1,idx_after);

    valid = isfinite(values);

    rmse = sqrt(mean((values(valid)-truth(valid)).^2));

    fprintf('%.3f       %.6f      %.6f      %.8f\n', ...
        lambda_list(m), ...
        J_est_all(m,idx12), ...
        J_est_all(m,idx20), ...
        rmse);

end

%% 7. 保存结果
lambda_result.t = t;
lambda_result.lambda_list = lambda_list;
lambda_result.J_true = J_true(1,:);
lambda_result.J_est_all = J_est_all;

save('lambda_comparison_result.mat','lambda_result');

fprintf('\n不同遗忘因子对比实验完成！\n');
