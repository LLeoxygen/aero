%% 示例飞行器重量-重心包线
% payload 连续可变 0~35kg

% === 1. 参数设置（只需改这里）===
% 固定部件 [重量kg, 重心距翼根前缘m]
fixed_comp = [
              5.5, 0.24; % wing
              3.5, -1.95; % elevator
              5.3, 0.18; % fuselage
              7.5, 0; % motor
              1.8, -0.10; % landing_gear
              7.5, -0.98; % engine
              13.5, 0.30; % structure
              0.4, 0.47; % RTK
              0.5, 0.93; % pitot
              0.5, 0.08; % avionics
              0.4, 0.07; % datalink
              0.2, 0.19; % DC-DC front
              0.2, 0.18; % junction
              0.2, -0.48; % DC-DC back
              0.5, -0.53; % IMU
              0.2, -0.53; % ECU
              4.5, -0.71; % battery
              15, -0.20; % fuel
              ];

% 任务载荷（唯一可变项）
W_payload_min = 0; % 空载 [kg]
W_payload_std = 20; % 标准任务载荷 [kg]
W_payload_max = 35; % 最大任务载荷 [kg]
X_payload = 0.68; % 任务载荷重心 [m]

MAC = 0.50; % 平均气动弦长 [m]
xNP = 0.12 * MAC; % 焦点（中性点）[m]
xLim = [xNP - 0.1 * MAC, xNP + 0.1 * MAC]; % 设计重心限值 [m]

% === 2. 解析计算包线 ===
W_fixed = sum(fixed_comp(:, 1));
Xcg_fixed = dot(fixed_comp(:, 1), fixed_comp(:, 2)) / W_fixed;

% 分两段扫描（最小→标准 为虚线，标准→最大 为实线）
Wp_low = linspace(W_payload_min, W_payload_std, 100);
Wp_high = linspace(W_payload_std, W_payload_max, 100);

W_low = W_fixed + Wp_low;
Xcg_low = (W_fixed * Xcg_fixed + Wp_low * X_payload) ./ W_low;

W_high = W_fixed + Wp_high;
Xcg_high = (W_fixed * Xcg_fixed + Wp_high * X_payload) ./ W_high;

% 合并用于 fill 与坐标范围
W_total = [W_low, W_high(2:end)];
Xcg_total = [Xcg_low, Xcg_high(2:end)];

% === 3. 绘图 ===
figure('Color', 'w', 'Position', [400 300 700 450]);
hold on; grid on; box on;

pct = @(x) x / MAC * 100;
X_pct_low = pct(Xcg_low);
X_pct_high = pct(Xcg_high);
X_pct_all = pct(Xcg_total);

W_min = min(W_total);
W_max = max(W_total);
x_front = pct(xLim(1));
x_rear = pct(xLim(2));

% 包线填充（限制在前后限内）
band = 3; % 半带宽 [ %MAC]
X_poly = [X_pct_all - band, fliplr(X_pct_all + band)];
W_poly = [W_total, fliplr(W_total)];
[X_clip, W_clip] = clipPolyVertical(X_poly, W_poly, x_front, x_rear);
fill(X_clip, W_clip, [0.25 0.55 0.90], 'FaceAlpha', 0.25, 'EdgeColor', 'none');

% 包线低段（最小载荷→标准载荷）：虚线
plot(X_pct_low, W_low, 'b--', 'LineWidth', 2.5);

% 包线高段（标准载荷→最大载荷）：实线
plot(X_pct_high, W_high, 'b-', 'LineWidth', 2.5);

% 三个端点标记（不加入图例）
plot(X_pct_low(1), W_low(1), 'bo', 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(X_pct_low(end), W_low(end), 'bd', 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'HandleVisibility', 'off');
plot(X_pct_high(end), W_high(end), 'bo', 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'HandleVisibility', 'off');

% 设计限值（垂直参考线）
plot(x_front * [1 1], [W_min * 0.98, W_max * 1.02], 'r--', 'LineWidth', 1.5);
plot(x_rear * [1 1], [W_min * 0.98, W_max * 1.02], 'r--', 'LineWidth', 1.5);

% 焦点
plot(pct(xNP), W_max, 'rp', 'MarkerSize', 20, 'MarkerFaceColor', 'r');

% 端点文字标注（由下到上：空载→标准载荷→最大载荷）
text(X_pct_low(1), W_low(1), sprintf('  空载 %.0fkg', W_payload_min), ...
    'VerticalAlignment', 'top', 'FontSize', 9);
text(X_pct_low(end), W_low(end), sprintf('  标准载荷 %.0fkg', W_payload_std), ...
    'VerticalAlignment', 'top', 'FontSize', 9);
text(X_pct_high(end), W_high(end), sprintf('  最大载荷 %.0fkg', W_payload_max), ...
    'VerticalAlignment', 'top', 'FontSize', 9);

xlabel('重心位置 (%MAC)');
ylabel('起飞重量 (kg)');
title('示例飞行器重量-重心包线');

legend('允许区域', '重心包线', '重心包线', '重心前限', '重心后限', '焦点', 'Location', 'northwest');

set(gca, 'FontSize', 11, 'LineWidth', 1);

% 自适应坐标范围：右边以焦点位置为基准
xlim([-50, 40]);
ylim([W_min - 10, W_max + 5]);

hold off;
drawnow;
uiwait(gcf);

%% 局部函数：多边形垂直裁切
function [xc, yc] = clipPolyVertical(x, y, x_min, x_max)
    % Sutherland-Hodgman 裁切：垂直条带 [x_min, x_max]
    [xc, yc] = clipLeft(x, y, x_min);
    [xc, yc] = clipRight(xc, yc, x_max);
end

function [xc, yc] = clipLeft(x, y, xe)
    xc = []; yc = [];
    n = numel(x);

    for i = 1:n
        j = mod(i, n) + 1;
        xi = x(i); yi = y(i);
        xj = x(j); yj = y(j);
        ini = xi >= xe;
        inj = xj >= xe;

        if ini && inj
            xc = [xc, xj]; yc = [yc, yj];
        elseif ini && ~inj
            t = (xe - xi) / (xj - xi);
            xc = [xc, xe]; yc = [yc, yi + t * (yj - yi)];
        elseif ~ini && inj
            t = (xe - xi) / (xj - xi);
            xc = [xc, xe, xj]; yc = [yc, yi + t * (yj - yi), yj];
        end

    end

end

function [xc, yc] = clipRight(x, y, xe)
    xc = []; yc = [];
    n = numel(x);

    for i = 1:n
        j = mod(i, n) + 1;
        xi = x(i); yi = y(i);
        xj = x(j); yj = y(j);
        ini = xi <= xe;
        inj = xj <= xe;

        if ini && inj
            xc = [xc, xj]; yc = [yc, yj];
        elseif ini && ~inj
            t = (xe - xi) / (xj - xi);
            xc = [xc, xe]; yc = [yc, yi + t * (yj - yi)];
        elseif ~ini && inj
            t = (xe - xi) / (xj - xi);
            xc = [xc, xe, xj]; yc = [yc, yi + t * (yj - yi), yj];
        end

    end

end
