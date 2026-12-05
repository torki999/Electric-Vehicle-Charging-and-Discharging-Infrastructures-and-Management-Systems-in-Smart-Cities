function h = ev_funnel_plot(y, v, pooled, ttl, xlab, labels)
%EV_FUNNEL_PLOT  Contour-enhanced funnel plot (MATLAB R2018a compatible).
%
%   H = EV_FUNNEL_PLOT(Y,V,POOLED,TTL,XLAB,LABELS) plots effect estimate
%   against standard error, inverted so the most precise studies sit at the
%   top, and overlays the pseudo 95% and 99% confidence contours expected
%   under no small-study effect.
%
%   Asymmetry about the pooled estimate is the visual signature of
%   publication bias, though with few studies the plot is indicative only and
%   should be read alongside the Egger regression test.
%
%   Author : Turki G. Alghamdi, Jouf University.

if nargin < 6, labels = {}; end
se    = sqrt(v(:)); y = y(:);
cBlue = [0.0000 0.4470 0.7410];
cRed  = [0.8500 0.3250 0.0980];
cGrey = [0.5000 0.5000 0.5000];

h = gcf;
set(h, 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 14.2 11.7], ...
       'PaperPositionMode', 'auto');
ax = axes('Parent', h); hold(ax, 'on'); box(ax, 'on');

seMax = 1.18 * max(se);
ss    = linspace(0, seMax, 200)';

p99 = patch('Parent', ax, 'XData', [pooled - 2.575*ss; flipud(pooled + 2.575*ss)], ...
      'YData', [ss; flipud(ss)], 'FaceColor', [0.90 0.90 0.90], 'EdgeColor', 'none');
p95 = patch('Parent', ax, 'XData', [pooled - 1.96*ss; flipud(pooled + 1.96*ss)], ...
      'YData', [ss; flipud(ss)], 'FaceColor', [0.97 0.97 0.97], 'EdgeColor', 'none');
plot(ax, pooled - 1.96*ss,  ss, '-', 'Color', cGrey, 'LineWidth', 0.7);
plot(ax, pooled + 1.96*ss,  ss, '-', 'Color', cGrey, 'LineWidth', 0.7);
plot(ax, pooled - 2.575*ss, ss, ':', 'Color', cGrey, 'LineWidth', 0.7);
plot(ax, pooled + 2.575*ss, ss, ':', 'Color', cGrey, 'LineWidth', 0.7);
plot(ax, [pooled pooled], [0 seMax], '--', 'Color', cRed, 'LineWidth', 1.1);

ps = plot(ax, y, se, 'o', 'MarkerSize', 7, 'MarkerFaceColor', cBlue, ...
          'MarkerEdgeColor', 'k', 'LineWidth', 0.5);
for i = 1:numel(labels)
    text(ax, y(i), se(i), ['  ' labels{i}], 'FontSize', 7.2, ...
         'FontName', 'Helvetica', 'Interpreter', 'none', ...
         'VerticalAlignment', 'middle');
end

set(ax, 'YDir', 'reverse', 'YLim', [0 seMax], 'FontName', 'Helvetica', ...
        'FontSize', 8.5, 'TickDir', 'out', 'LineWidth', 0.7);
xlabel(ax, xlab, 'FontSize', 9, 'FontName', 'Helvetica');
ylabel(ax, 'Standard error', 'FontSize', 9, 'FontName', 'Helvetica');
title(ax, ttl, 'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Helvetica');
legend(ax, [ps p95 p99], {'Study estimate', 'Pseudo 95% region', ...
       'Pseudo 99% region'}, 'Location', 'southoutside', ...
       'Orientation', 'horizontal', 'FontSize', 8, 'Box', 'off');
hold(ax, 'off');
end
