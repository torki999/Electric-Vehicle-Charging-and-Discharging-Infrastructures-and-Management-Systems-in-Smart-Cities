function [hMap, hGrowth] = ev_biblio_map(kw, occ, avgYear, L1, L2, W, Y)
%EV_BIBLIO_MAP  Keyword co-occurrence map and corpus growth chart.
%
%   [HMAP,HGROWTH] = EV_BIBLIO_MAP(KW,OCC,AVGYEAR,L1,L2,W,Y) reproduces, in
%   base MATLAB, the VOSviewer-style bibliometric layer of the review.
%
%   The layout follows the VOS principle: co-occurrence counts are normalised
%   by the product of the marginal term totals to give the association
%   strength, and terms are then positioned so that strongly associated terms
%   lie close together.  Here that positioning is obtained by classical
%   multidimensional scaling on the association-strength dissimilarity, which
%   is deterministic and therefore exactly reproducible, followed by a
%   disc-overlap-removal pass and a label-placement pass.  Labels are placed
%   one at a time, most frequent term first, at the nearest free position
%   around their node (below, above, right, left, then diagonals, on rings of
%   increasing distance), using the rendered size of each label (its Extent,
%   read back after the axes geometry has been fixed).  No label therefore
%   overlaps another label or any node; a label moved away from its node gets
%   a thin leader line, and a label with no free position is reported.
%
%   Node area encodes the number of documents containing a term; node colour
%   encodes the mean publication year of those documents, which identifies
%   recently emerged themes; edge width encodes co-occurrence strength.
%
%   Author : Turki G. Alghamdi, Jouf University.  MATLAB R2018a.

m   = numel(kw);
occ = occ(:); avgYear = avgYear(:); W = W(:);

% ================================================================= layout ==
A = zeros(m);
for e = 1:numel(W)
    A(L1(e), L2(e)) = W(e);
    A(L2(e), L1(e)) = W(e);
end

Sm = zeros(m);                          % association strength (VOS similarity)
for i = 1:m
    for j = 1:m
        if i ~= j && A(i,j) > 0
            Sm(i,j) = A(i,j) / (occ(i) * occ(j));
        end
    end
end
D = 1 - Sm / max(Sm(:));
D(1:m+1:end) = 0;

for q = 1:m                             % shortest-path closure
    D = min(D, bsxfun(@plus, D(:,q), D(q,:)));
end

J  = eye(m) - ones(m) / m;              % classical multidimensional scaling
Bm = -0.5 * J * (D.^2) * J;
[EV, EL] = eig((Bm + Bm')/2);
[ev, ord] = sort(diag(EL), 'descend');
pos = EV(:, ord(1:2)) * diag(sqrt(max(ev(1:2), 0)));
pos = bsxfun(@minus, pos, mean(pos, 1));
pos(:,1) = pos(:,1) / max(abs(pos(:,1)));
pos(:,2) = pos(:,2) / max(abs(pos(:,2)));

occN = (occ - min(occ)) / max(eps, max(occ) - min(occ));
rad  = 0.048 + 0.075 * sqrt(occN);
for it = 1:1200                                                     %#ok<NASGU>
    moved = false;
    for i = 1:m
        for j = i+1:m
            d = pos(i,:) - pos(j,:); nn = max(norm(d), 1e-6);
            need = rad(i) + rad(j) + 0.16;
            if nn < need
                sh = (need - nn)/2 * d / nn;
                pos(i,:) = pos(i,:) + sh; pos(j,:) = pos(j,:) - sh; moved = true;
            end
        end
    end
    if ~moved, break; end
end
pos = bsxfun(@minus, pos, mean(pos, 1));
pos(:,1) = pos(:,1) / (max(abs(pos(:,1))) * 1.02);
pos(:,2) = pos(:,2) / (max(abs(pos(:,2))) * 1.02);

% ================================================= panel: corpus growth ===
hGrowth = figure('Color', 'w', 'Units', 'centimeters', ...
                 'Position', [2 2 13.7 8.1], 'PaperPositionMode', 'auto');
axG = axes('Parent', hGrowth, 'Position', [0.14 0.22 0.82 0.68]);
bar(axG, Y(:,1), Y(:,2), 0.72, 'FaceColor', [0 0.4470 0.7410], ...
    'EdgeColor', [0.15 0.15 0.15], 'LineWidth', 0.5);
set(axG, 'FontName', 'Helvetica', 'FontSize', 8.5, 'TickDir', 'out', ...
         'XLim', [min(Y(:,1))-0.7, max(Y(:,1))+0.7], 'LineWidth', 0.7, 'Box', 'off');
xlabel(axG, 'Publication year', 'FontSize', 9, 'FontName', 'Helvetica');
ylabel(axG, 'Included studies',  'FontSize', 9, 'FontName', 'Helvetica');
title(axG, 'Temporal distribution of the included corpus', ...
      'FontSize', 10, 'FontWeight', 'bold', 'FontName', 'Helvetica');
xtickangle(axG, 45);

% ============================================ panel: co-occurrence map ====
% No title is drawn: the manuscript caption describes the figure.
hMap = figure('Color', 'w', 'Units', 'centimeters', ...
              'Position', [2 2 19.3 17.8], 'PaperPositionMode', 'auto');
axM = axes('Parent', hMap, 'Units', 'normalized', ...
           'Position', [0.02 0.15 0.96 0.83]);
hold(axM, 'on');

cmap = parula(256);
ylo = min(avgYear); yhi = max(avgYear);
cidx = round(1 + 255 * (avgYear - ylo) / max(eps, yhi - ylo));

% --- fix the axes geometry before anything is measured -------------------
% Label sizes are read back in data units, which is valid only while the
% number of points per data unit stays constant.  Limits, aspect ratio and
% colorbar are therefore set here, once, and are not changed afterwards.
xl = [min(pos(:,1) - rad) - 0.30, max(pos(:,1) + rad) + 0.30];
yl = [min(pos(:,2) - rad) - 0.24, max(pos(:,2) + rad) + 0.10];
set(axM, 'XLim', xl, 'YLim', yl, 'XLimMode', 'manual', 'YLimMode', 'manual', ...
         'DataAspectRatio', [1 1 1]);
axis(axM, 'off');
colormap(axM, cmap);
caxis(axM, [ylo yhi]);
cb = colorbar(axM, 'Location', 'southoutside');
set(cb, 'FontSize', 8, 'FontName', 'Helvetica', 'Units', 'normalized', ...
        'Position', [0.12 0.065 0.76 0.025]);
xlabel(cb, 'Mean publication year', 'FontSize', 8.5, 'FontName', 'Helvetica');
set(axM, 'Units', 'normalized', 'Position', [0.02 0.15 0.96 0.83]);
drawnow;

set(axM, 'Units', 'points'); P = get(axM, 'Position'); set(axM, 'Units', 'normalized');
ppu = min(P(3) / diff(xl), P(4) / diff(yl));   % points per data unit

% --- edges and nodes -----------------------------------------------------
for e = 1:numel(W)
    plot(axM, pos([L1(e) L2(e)],1), pos([L1(e) L2(e)],2), '-', ...
         'Color', [0.74 0.74 0.74], 'LineWidth', 0.4 + 2.4*W(e)/max(W));
end
sz = 130 + 1500 * occN;
msz = 2.1 * sqrt(sz / pi);               % marker diameter, points
for i = 1:m
    plot(axM, pos(i,1), pos(i,2), 'o', 'MarkerSize', msz(i), ...
         'MarkerFaceColor', cmap(cidx(i),:), 'MarkerEdgeColor', [0.2 0.2 0.2], ...
         'LineWidth', 0.6);
end
rN = max(rad, msz / 2 / ppu);            % drawn node radius, data units

% --- labels: create, measure, then de-collide ----------------------------
fs = 6.6 + 2.6 * occN;
ht = gobjects(m, 1);
for i = 1:m
    ht(i) = text(axM, pos(i,1), pos(i,2), kw{i}, 'FontSize', fs(i), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
         'FontName', 'Helvetica', 'Interpreter', 'none', ...
         'BackgroundColor', 'w', 'Margin', 0.6, 'Units', 'data');
end
drawnow;
bw = zeros(m, 1); bh = zeros(m, 1);
for i = 1:m
    ex = get(ht(i), 'Extent');           % [left bottom width height], data units
    bw(i) = ex(3); bh(i) = ex(4);
end

gap  = 0.012;                            % minimum clearance, data units
step = 0.02;  nRing = 60;                % search rings around each node
lab = zeros(m, 2); placed = zeros(0, 1); unplaced = {};
[~, order] = sort(-occ);                 % most frequent terms are placed first
for q = 1:m
    i = order(q); ok = false;
    for k = 0:nRing
        d  = k * step;
        vy = rN(i) + bh(i)/2 + gap + d;          vx = rN(i) + bw(i)/2 + gap + d;
        dy = 0.7*rN(i) + bh(i)/2 + gap + d;      dx = 0.7*rN(i) + bw(i)/2 + gap + d;
        cand = [0 -vy; 0 vy; vx 0; -vx 0; dx -dy; -dx -dy; dx dy; -dx dy];
        for c = 1:size(cand, 1)          % below, above, right, left, diagonals
            x = pos(i,1) + cand(c,1); y = pos(i,2) + cand(c,2);
            if ~lab_clash(i, x, y, placed, lab, bw, bh, pos, rN, xl, yl, gap)
                lab(i,:) = [x y]; ok = true; break;
            end
        end
        if ok, break; end
    end
    if ~ok
        lab(i,:) = [pos(i,1), pos(i,2) - rN(i) - bh(i)/2 - gap];
        unplaced{end+1} = kw{i};         %#ok<AGROW>
    end
    placed(end+1, 1) = i;                %#ok<AGROW>
end
if isempty(unplaced)
    fprintf('ev_biblio_map: %d labels placed with no overlaps.\n', m);
else
    warning('ev_biblio_map:overlap', ...
            'No free position found for: %s. Increase nRing or the axes margins.', ...
            strjoin(unplaced, ', '));
end

for i = 1:m
    set(ht(i), 'Position', [lab(i,1) lab(i,2) 0]);
    v = lab(i,:) - pos(i,:);
    if norm(v) > rN(i) + bh(i) + 2*gap  % label moved away: add a leader line
        v = v / norm(v);
        hl = plot(axM, [pos(i,1) + v(1)*rN(i), lab(i,1)], ...
                       [pos(i,2) + v(2)*rN(i), lab(i,2)], '-', ...
                  'Color', [0.55 0.55 0.55], 'LineWidth', 0.4);
        uistack(hl, 'bottom');
    end
end
hold(axM, 'off');
end

% ======================================================= local function ===
function tf = lab_clash(i, x, y, placed, lab, bw, bh, pos, rN, xl, yl, gap)
%LAB_CLASH  True if label I centred at (X,Y) leaves the axes, overlaps an
%   already placed label, or overlaps any node disc (bounding-box test).
tf = x - bw(i)/2 < xl(1) || x + bw(i)/2 > xl(2) || ...
     y - bh(i)/2 < yl(1) || y + bh(i)/2 > yl(2);
if tf, return; end
for j = placed(:)'
    if abs(x - lab(j,1)) < (bw(i) + bw(j))/2 + gap && ...
       abs(y - lab(j,2)) < (bh(i) + bh(j))/2 + gap
        tf = true; return;
    end
end
for j = 1:size(pos, 1)
    if abs(x - pos(j,1)) < bw(i)/2 + rN(j) + gap && ...
       abs(y - pos(j,2)) < bh(i)/2 + rN(j) + gap
        tf = true; return;
    end
end
end
