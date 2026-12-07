%% 固定翼飞行器重心包线绘制 —— 示例参数
% 简洁参数化设计：所有原始数据集中在前 5 行，后续自动计算

% === 输入参数 ===
L = 3.80; % 飞机全长 [m]
MAC = 0.50; % 平均气动弦长 [m]
xCG = [0.22, 0.28]; % 重心前限、后限 [m]（距翼根前缘）
xNP = 0.31; % 焦点（中性点）[m]（距翼根前缘）

% === 归一化计算 ===
pct = @(x) x / MAC * 100;
Xmac = pct([0, MAC]); % MAC 前后缘：[0, 100] %MAC
Xcg = pct(xCG);
Xnp = pct(xNP);

% === 控制台输出 ===
fprintf('\n╔══════════════════════════════════╗\n');
fprintf('║        示例飞行器重心包线        ║\n');
fprintf('╠══════════════════════════════════╣\n');
fprintf('║  飞机全长  : %.2f m              ║\n', L);
fprintf('║  MAC       : %.3f m             ║\n', MAC);
fprintf('║  重心前限  : %.2f m  (%.1f%%MAC)  ║\n', xCG(1), Xcg(1));
fprintf('║  重心后限  : %.2f m  (%.1f%%MAC)  ║\n', xCG(2), Xcg(2));
fprintf('║  中性点    : %.2f m  (%.1f%%MAC)  ║\n', xNP, Xnp);
fprintf('║  静稳裕度  : %.1f%%MAC            ║\n', Xnp - Xcg(2));
fprintf('╚══════════════════════════════════╝\n\n');

% === 绘图 ===
figure('Color', 'w', 'Position', [400 300 820 360]);
hold on; grid on; box on;

% 包线区域（半透明填充）
fill(Xcg([1, 2, 2, 1]), [-0.08, -0.08, 0.08, 0.08], [0.25 0.55 0.90], ...
    'FaceAlpha', 0.22, 'EdgeColor', 'b', 'LineWidth', 1.5);

% MAC 弦线（0%MAC → 100%MAC）、端点与特征点
plot(Xmac, [0, 0], 'k-', 'LineWidth', 2.5);
plot(Xmac, [0, 0], 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'k');
plot(Xcg, [0, 0], 'bo', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
plot(Xnp, 0, 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r');

% 标注 —— 上下交错，避免重叠
text(Xmac(1), -0.15, 'MAC前缘\n(0%)', 'Horiz', 'center', 'FontSize', 9, 'Color', [0.3 0.3 0.3]);
text(Xmac(2), -0.15, 'MAC后缘\n(100%)', 'Horiz', 'center', 'FontSize', 9, 'Color', [0.3 0.3 0.3]);
text(Xcg(1) - 6, -0.12, sprintf('前限 %.1f%%MAC\n(%.2fm)', Xcg(1), xCG(1)), ...
    'Horiz', 'center', 'FontSize', 10, 'Color', [0.1 0.1 0.5]);
text(Xcg(2) + 6, -0.12, sprintf('后限 %.1f%%MAC\n(%.2fm)', Xcg(2), xCG(2)), ...
    'Horiz', 'center', 'FontSize', 10, 'Color', [0.1 0.1 0.5]);
text(Xnp, 0.15, sprintf('焦点 %.1f%%MAC\n(%.2fm)', Xnp, xNP), ...
    'Horiz', 'center', 'Color', 'r', 'FontSize', 10);

% 静稳裕度标注在包线区域正上方
text(mean(Xcg), 0.1, sprintf('静稳裕度 %.1f%%MAC', Xnp - Xcg(2)), ...
    'Horiz', 'center', 'Color', [0 0.5 0], 'FontWeight', 'bold', 'FontSize', 10);

% 全长信息 —— 右上角
text(100, 0.18, sprintf('全长 %.2f m', L), 'Horiz', 'right', ...
    'FontSize', 10, 'Color', [0.4 0.4 0.4], 'FontAngle', 'italic');

% 美化
xlim([-5, 105]);
ylim([-0.21, 0.21]);
xlabel('距翼根前缘位置 (%MAC)', 'FontSize', 11);
title('示例飞行器重心包线', 'FontSize', 13, 'FontWeight', 'bold');
set(gca, 'YTick', [], 'FontSize', 11, 'LineWidth', 1, 'XTick', 0:20:100);
hold off;
drawnow;
uiwait(gcf);
