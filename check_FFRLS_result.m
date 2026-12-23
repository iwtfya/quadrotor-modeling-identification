
%% 检查RLS与FF-RLS参数估计结果
clc;
clear;
close all;

load('FF_RLS_simulation_result.mat');

t = FF_RLS_result.t;
J_true = FF_RLS_result.J_true;
J_RLS = FF_RLS_result.J_RLS;
J_FFRLS = FF_RLS_result.J_FFRLS;

%% 1. 检查关键时刻的横滚转动惯量估计值
check_time = [2, 5, 9, 10.5, 12, 15, 18, 20];

fprintf('\n横滚通道转动惯量估计结果：\n');
fprintf('时间(s)  真实值       RLS估计      FF-RLS估计\n');

for i = 1:length(check_time)

    [~,idx] = min(abs(t-check_time(i)));

    fprintf('%6.1f  %10.6f  %10.6f  %10.6f\n', ...
        t(idx),J_true(1,idx), ...
        J_RLS(1,idx),J_FFRLS(1,idx));

end

%% 2. 绘制横滚通道参数跟踪局部放大图
figure('Name','横滚通道参数跟踪局部放大');

plot(t,J_true(1,:),'k','LineWidth',1.8);
hold on;

plot(t,J_RLS(1,:),'b--','LineWidth',1.2);

plot(t,J_FFRLS(1,:),'r','LineWidth',1.2);

xline(10,'k:','参数变化时刻');

ylim([0,0.06]);
xlim([0,20]);

grid on;
xlabel('时间(s)');
ylabel('转动惯量(kg·m^2)');

legend('真实参数','传统RLS','FF-RLS');
title('横滚通道转动惯量估计局部放大');

%% 3. 单独观察参数变化后的跟踪过程
figure('Name','参数变化后局部跟踪');

plot(t,J_true(1,:),'k','LineWidth',1.8);
hold on;

plot(t,J_RLS(1,:),'b--','LineWidth',1.2);

plot(t,J_FFRLS(1,:),'r','LineWidth',1.2);

xline(10,'k:','参数变化时刻');

xlim([9,20]);
ylim([0.015,0.055]);

grid on;
xlabel('时间(s)');
ylabel('转动惯量(kg·m^2)');

legend('真实参数','传统RLS','FF-RLS');
title('横滚通道参数变化后的跟踪效果');
