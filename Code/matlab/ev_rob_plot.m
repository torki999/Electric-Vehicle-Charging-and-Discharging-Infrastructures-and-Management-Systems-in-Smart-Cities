function h = ev_rob_plot(study, domains, J, overall)
%EV_ROB_PLOT  Risk-of-bias traffic-light plot (MATLAB R2018a compatible).
%
%   H = EV_ROB_PLOT(STUDY, DOMAINS, J, OVERALL) draws the per-study,
%   per-domain risk-of-bias summary required by PRISMA 2020 item 18.
%
%     STUDY    {k x 1} cell of char, study labels
%     DOMAINS  {d x 1} cell of char, domain labels
%     J        [k x d] judgement codes: 1 = Low, 2 = Moderate, 3 = Serious
%     OVERALL  [k x 1] overall judgement code, same scale
%
%   Colours follow the convention used by the Cochrane robvis tool: green for
%   low, amber for moderate, red for serious.  Because the underlying
%   judgements are made by a single reviewer against written criteria, the
%   figure is presented as a transparent record of those judgements rather
%   than as an inter-rater-validated instrument.
%
%   Author : Turki G. Alghamdi, Jouf University.  MATLAB R2018a.

k = numel(study); d = numel(domains);
cLow = [0.30 0.69 0.31];
cMod = [0.98 0.75 0.18];
cSer = [0.84 0.19 0.15];
cols = [cLow; cMod; cSer];
sym  = {'+', '-', 'x'};

h = gcf;
set(h, 'Color', 'w', 'Units', 'centimeters', ...
       'Position', [1 1 18.5 0.62*k + 5.0], 'PaperPositionMode', 'auto');
ax = axes('Parent', h, 'Position', [0.30 0.10 0.56 0.78]);
hold(ax, 'on');

r = 0.36;                                  % marker radius in axis units
th = linspace(0, 2*pi, 60);
for i = 1:k
    y = k - i + 1;
    for j = 1:d
        c = cols(J(i,j), :);
        patch('Parent', ax, 'XData', j + r*cos(th), 'YData', y + r*sin(th), ...
              'FaceColor', c, 'EdgeColor', [0.25 0.25 0.25], 'LineWidth', 0.5);
        text(ax, j, y, sym{J(i,j)}, 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'middle', 'FontSize', 8, ...
             'FontWeight', 'bold', 'Color', 'w', 'FontName', 'Helvetica');
    end
    c = cols(overall(i), :);
    patch('Parent', ax, 'XData', d + 1.4 + r*cos(th), 'YData', y + r*sin(th), ...
          'FaceColor', c, 'EdgeColor', [0.15 0.15 0.15], 'LineWidth', 1.1);
    text(ax, d + 1.4, y, sym{overall(i)}, 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'middle', 'FontSize', 8, 'FontWeight', 'bold', ...
         'Color', 'w', 'FontName', 'Helvetica');
    text(ax, 0.35, y, study{i}, 'HorizontalAlignment', 'right', ...
         'FontSize', 8, 'FontName', 'Helvetica', 'Interpreter', 'none');
end

for j = 1:d
    text(ax, j, k + 0.95, domains{j}, 'HorizontalAlignment', 'left', ...
         'Rotation', 42, 'FontSize', 8, 'FontWeight', 'bold', ...
         'FontName', 'Helvetica', 'Interpreter', 'none');
end
text(ax, d + 1.4, k + 0.95, 'Overall', 'HorizontalAlignment', 'left', ...
     'Rotation', 42, 'FontSize', 8, 'FontWeight', 'bold', ...
     'FontName', 'Helvetica');

set(ax, 'XLim', [0.3 d + 2.1], 'YLim', [0.3 k + 0.8], ...
        'XTick', [], 'YTick', [], 'Box', 'off', 'XColor', 'none', ...
        'YColor', 'none');

% ---- legend ------------------------------------------------------------
text(ax, 0.35, -0.45, 'Risk of bias:', 'HorizontalAlignment', 'right', ...
     'VerticalAlignment', 'middle', 'FontSize', 8, 'FontWeight', 'bold', ...
     'FontName', 'Helvetica', 'Clipping', 'off');
lg = {'Low', 'Moderate', 'Serious'};
for m = 1:3
    x0 = 0.9 + (m-1) * 1.9;
    patch('Parent', ax, 'XData', x0 + 0.30*cos(th), ...
          'YData', -0.45 + 0.30*sin(th), 'FaceColor', cols(m,:), ...
          'EdgeColor', [0.25 0.25 0.25], 'LineWidth', 0.5, 'Clipping', 'off');
    text(ax, x0 + 0.42, -0.45, lg{m}, 'FontSize', 8, ...
         'VerticalAlignment', 'middle', 'FontName', 'Helvetica', ...
         'Clipping', 'off');
end
hold(ax, 'off');
end
