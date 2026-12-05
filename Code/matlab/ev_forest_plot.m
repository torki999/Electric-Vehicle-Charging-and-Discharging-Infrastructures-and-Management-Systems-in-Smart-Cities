function h = ev_forest_plot(P)
%EV_FOREST_PLOT  Publication-quality forest plot (MATLAB R2018a compatible).
%
%   H = EV_FOREST_PLOT(P) draws a forest plot from the struct P with fields:
%
%     P.labels    {k x 1} cell of char, study labels (left column)
%     P.est       [k x 1] study effect estimates
%     P.lo,P.hi   [k x 1] study confidence limits
%     P.w         [k x 1] weights, used for marker area
%     P.pooled    scalar pooled estimate
%     P.pLo,P.pHi pooled confidence limits
%     P.piLo,P.piHi (optional) prediction-interval limits
%     P.groups    (optional) {k x 1} cell of char, subgroup label per study
%     P.xlabel, P.title, P.xlim, P.refline, P.annot, P.annotHdr
%
%   Only functions available in MATLAB R2018a are used; XLINE, YLINE,
%   TILEDLAYOUT, SGTITLE and EXPORTGRAPHICS all postdate that release and are
%   deliberately avoided.
%
%   Author : Turki G. Alghamdi, Jouf University.

k = numel(P.est);
if ~isfield(P,'refline'),  P.refline  = [];   end
if ~isfield(P,'groups'),   P.groups   = [];   end
if ~isfield(P,'annot'),    P.annot    = [];   end
if ~isfield(P,'annotHdr'), P.annotHdr = '';   end
if ~isfield(P,'w') || isempty(P.w), P.w = ones(k,1); end

cBlue = [0.0000 0.4470 0.7410];
cRed  = [0.8500 0.3250 0.0980];
cGrey = [0.4000 0.4000 0.4000];

if isempty(P.groups)
    rowStudy = (1:k)'; nRows = k + 2; hdrRows = []; hdrText = {};
else
    lev      = unique(P.groups, 'stable');
    rowStudy = zeros(k,1); hdrRows = zeros(numel(lev),1); hdrText = cell(numel(lev),1);
    r = 0;
    for i = 1:numel(lev)
        r = r + 1; hdrRows(i) = r; hdrText{i} = lev{i};
        idx = find(strcmp(P.groups, lev{i}));
        for j = 1:numel(idx), r = r + 1; rowStudy(idx(j)) = r; end
        r = r + 0.4;
    end
    nRows = r + 2;
end
yOf = @(r) nRows - r;

h = gcf;
set(h, 'Color', 'w', 'Units', 'centimeters', ...
       'Position', [2 2 19.5 1.02*nRows + 4.6], 'PaperPositionMode', 'auto');
ax = axes('Parent', h, 'Position', [0.36 0.11 0.38 0.79]);
hold(ax, 'on'); box(ax, 'on');

if ~isempty(P.refline)
    plot(ax, [P.refline P.refline], [-1 nRows+1], ':', 'Color', cGrey, 'LineWidth', 0.9);
end
plot(ax, [P.pooled P.pooled], [-1 nRows+1], '--', 'Color', cRed, 'LineWidth', 0.9);

wN = (P.w - min(P.w)) / max(eps, (max(P.w) - min(P.w)));
mk = 4 + wN * 9;
for i = 1:k
    y = yOf(rowStudy(i));
    plot(ax, [P.lo(i) P.hi(i)], [y y], '-', 'Color', cBlue, 'LineWidth', 1.1);
    plot(ax, [P.lo(i) P.lo(i)], y + [-0.16 0.16], '-', 'Color', cBlue, 'LineWidth', 1.1);
    plot(ax, [P.hi(i) P.hi(i)], y + [-0.16 0.16], '-', 'Color', cBlue, 'LineWidth', 1.1);
    plot(ax, P.est(i), y, 's', 'MarkerSize', mk(i), ...
         'MarkerFaceColor', cBlue, 'MarkerEdgeColor', cBlue);
end

yD = yOf(nRows - 1.1);
patch('Parent', ax, 'XData', [P.pLo P.pooled P.pHi P.pooled], ...
      'YData', yD + [0 0.34 0 -0.34], ...
      'FaceColor', cRed, 'EdgeColor', cRed, 'FaceAlpha', 0.92);

if isfield(P,'piLo') && ~isnan(P.piLo)
    yP = yD - 0.66;
    plot(ax, [P.piLo P.piHi], [yP yP], '-', 'Color', cGrey, 'LineWidth', 1.6);
    plot(ax, [P.piLo P.piLo], yP + [-0.14 0.14], '-', 'Color', cGrey, 'LineWidth', 1.6);
    plot(ax, [P.piHi P.piHi], yP + [-0.14 0.14], '-', 'Color', cGrey, 'LineWidth', 1.6);
end

if isfield(P,'xlim') && ~isempty(P.xlim)
    xl = P.xlim;
else
    lo = min([P.lo(:); P.pLo]); hi = max([P.hi(:); P.pHi]);
    pad = 0.12 * (hi - lo); xl = [lo - pad, hi + pad];
end
set(ax, 'XLim', xl, 'YLim', [-0.6 nRows + 0.6], 'YTick', [], ...
        'FontName', 'Helvetica', 'FontSize', 8.5, 'TickDir', 'out', ...
        'LineWidth', 0.7);
xlabel(ax, P.xlabel, 'FontSize', 9, 'FontName', 'Helvetica');
title(ax, P.title, 'FontSize', 10.5, 'FontWeight', 'bold', 'FontName', 'Helvetica');

xTxt = xl(1) - 0.03 * diff(xl);
xAnn = xl(2) + 0.04 * diff(xl);
ind  = ''; if ~isempty(P.groups), ind = '    '; end
for i = 1:k
    text(ax, xTxt, yOf(rowStudy(i)), [ind P.labels{i}], ...
         'HorizontalAlignment', 'right', 'FontSize', 8.2, ...
         'FontName', 'Helvetica', 'Interpreter', 'none');
end
for i = 1:numel(hdrRows)
    text(ax, xTxt, yOf(hdrRows(i)), hdrText{i}, ...
         'HorizontalAlignment', 'right', 'FontSize', 8.4, ...
         'FontWeight', 'bold', 'FontName', 'Helvetica', 'Interpreter', 'none');
end
text(ax, xTxt, yD, 'Random-effects pooled estimate', ...
     'HorizontalAlignment', 'right', 'FontSize', 8.4, ...
     'FontWeight', 'bold', 'FontName', 'Helvetica');
if isfield(P,'piLo') && ~isnan(P.piLo)
    text(ax, xTxt, yD - 0.66, '95% prediction interval', ...
         'HorizontalAlignment', 'right', 'FontSize', 8.0, ...
         'FontAngle', 'italic', 'FontName', 'Helvetica', 'Color', cGrey);
end

if isempty(P.annot)
    P.annot = cell(k,1);
    for i = 1:k
        P.annot{i} = sprintf('%.1f [%.1f, %.1f]   %4.1f%%', ...
                             P.est(i), P.lo(i), P.hi(i), 100*P.w(i)/sum(P.w));
    end
    P.annotHdr = 'Estimate [95% CI]     Weight';
end
for i = 1:k
    text(ax, xAnn, yOf(rowStudy(i)), P.annot{i}, ...
         'HorizontalAlignment', 'left', 'FontSize', 7.6, ...
         'FontName', 'Courier', 'Interpreter', 'none');
end
text(ax, xAnn, nRows + 0.25, P.annotHdr, 'HorizontalAlignment', 'left', ...
     'FontSize', 7.8, 'FontWeight', 'bold', 'FontName', 'Helvetica');
text(ax, xAnn, yD, sprintf('%.1f [%.1f, %.1f]', P.pooled, P.pLo, P.pHi), ...
     'HorizontalAlignment', 'left', 'FontSize', 8.0, ...
     'FontWeight', 'bold', 'FontName', 'Courier');
hold(ax, 'off');
end
