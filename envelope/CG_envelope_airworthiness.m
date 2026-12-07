%% 用于适航审定文件的飞机重心包线绘制
% 坐标原点：翼根前缘
% x轴：重心后位置 / mm，正方向指向飞机机尾（图中向右）
% y轴：重量 / kg

clc; clear; close all;

%% === 飞机基本参数 ===
x_MAC = 1000; % MAC前缘位置，单位：mm
MAC = 500; % 平均气动弦长 MAC，单位：mm
W_max = 110; % 最大重量，单位：kg
W_min = 55; % 最小重量，单位：kg

%% === 重心前后限 ===
% 注意：本图布局为机尾在左、机头在右
% 左边（机尾侧）= 重心后限 = 18%MAC
% 右边（机头侧）= 重心前限 = 10%MAC
CG_rear_limit = x_MAC + 0.18 * MAC; % 重心后限，单位：mm（左侧）
CG_front_limit = x_MAC + 0.10 * MAC; % 重心前限，单位：mm（右侧）

%% === 构建矩形包线顶点 ===
% 矩形四个角点从左下角开始：
% (后限, W_min) -> (后限, W_max) -> (前限, W_max) -> (前限, W_min) -> (后限, W_min)
x_rect = [CG_rear_limit, CG_rear_limit, CG_front_limit, CG_front_limit, CG_rear_limit];
y_rect = [W_min, W_max, W_max, W_min, W_min];

%% === 绘图 ===
figure('Color', 'w', 'Position', [200 200 800 600]);
hold on; grid on; box on;

% 绘制重心包线：2.5宽度黑色实线，图例“重心包线”
plot(x_rect, y_rect, 'k-', 'LineWidth', 2.5, 'DisplayName', '重心包线');

%% === 图形标注与格式设置 ===
xlabel('机身站位 / mm', 'FontSize', 15, 'FontName', 'SimHei');
ylabel('重量 / kg', 'FontSize', 15, 'FontName', 'SimHei');
% title('重心包线', 'FontSize', 14, 'FontName', 'SimHei');

% 设置图例位置为 northwest，并指定图例框的长宽
h_leg = legend('Location', 'northwest', 'FontSize', 11, 'FontName', 'SimHei');
set(h_leg, 'Units', 'normalized', 'Position', [0.15, 0.82, 0.12, 0.05]); % [left, bottom, width, height]

% x轴正常方向：原点从0开始，往右数值递增（指向机尾）
set(gca, 'XDir', 'normal');

% 设置坐标范围（四舍五入到整数）
xlim([floor(round(CG_front_limit - 10) / 10) * 10, round(CG_rear_limit + 10)]); % 起始值抹零，结束值四舍五入
ylim([round(0.8 * W_min), round(1.12 * W_max)]);

% 设置坐标轴刻度
set(gca, 'XTick', floor(round(CG_front_limit - 10) / 10) * 10:5:round(CG_rear_limit + 10)); % x轴刻度，步长5，起始值抹零、结束值四舍五入
set(gca, 'YTick', 40:10:120); % y轴刻度：40, 50, ..., 120

%% === 标注限值 ===
% 在图上标注前限、后限
% text(CG_rear_limit, W_max, sprintf('  后限=%.0f%%MAC (%.1f mm)', 18, CG_rear_limit), ...
% 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left', 'FontSize', 10, 'Color', 'k');
% text(CG_front_limit, W_max, sprintf('  前限=%.0f%%MAC (%.1f mm)', 10, CG_front_limit), ...
% 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right', 'FontSize', 10, 'Color', 'k');

% hold off;

%% === 保存图形 ===
% print('-dpng', '-r300', 'CG_envelope_airworthiness.png');
