function D = fig04_phase_diagram(opts)
%FIG04_PHASE_DIAGRAM Reproduce Fig. 4: the (p, Kn) phase diagram at Kp = 0.5.
%
%   D = FIG04_PHASE_DIAGRAM(opts)
%
%   Scans the (p, Kn) plane, classifies each run with CLASSIFY_STATE, and
%   colours the plane by state.  The analytical boundaries of Sec. IV are
%   overlaid as black curves:
%
%     Kn = -(q/p) Kp        polarized saddle-node,  Eq. (30)   POLARIZED_CRITICAL_KN
%     Kn = -J               polarized Hopf,         Eq. (31)
%     p  = -(J+Kn)/(Kp-Kn)  async boundary,         Eq. (42)   ASYNC_CRITICAL_P
%     p  = 1/2              polarized existence,    Eq. (29)
%
%   The default grid covers the published figure, p in [0, 1] and
%   Kn in [-5, 0], with pvals and Knvals at cell centres so that the image
%   tiles exactly that rectangle.  The band -0.5 < Kn < 0 matters: for
%   Kp = 0.5 the whole saddle-node boundary Kn = -(q/p) Kp of the polarized
%   state (from (p, Kn) = (1/2, -1/2) to (1, 0)) lies inside it.
%   A scan of the paper's own figure gives, for the async boundary,
%   p_s = 0 at Kn = -1 and p_s ~ 0.75 at Kn = -5; ASYNC_CRITICAL_P returns
%   0 and 0.727, so the overlaid curves line up with the published ones.
%
%   OPTIONS (struct, all optional)
%     .pvals  [0.025:0.05:0.975] conformist fractions
%     .Knvals [-4.9:0.2:-0.1]    contrarian couplings (cell centres)
%     .N      [500]          system size.  The paper uses N = 5000; the O(N)
%                            right-hand side makes that feasible but it is
%                            still ~10x slower, so the default is reduced.
%                            NOTE the async boundary is a continuum result and
%                            comes out too small at N = 500 -- see the
%                            finite-size section of the README.  Raise N before
%                            drawing quantitative conclusions there.
%     .T      [1000]
%     .dt     [1.0]
%     .Kp     [0.5]
%     .seed   [7]
%     .merge  [true]         collapse the three unsteady states into a single
%                            'unsteady' category, as the published figure does.
%                            Set false to see breathing / swirling / active
%                            bands separately (that split is what Fig. 6 is
%                            for, and it is noisy on a coarse grid).
%     .save   [true]
%
%   OUTPUT
%     D - struct with .pvals .Knvals .label (cell array) .code (numeric grid)
%         .Smax .Smin .V, saved to results/fig04_data.mat
%
%   RUNTIME: numel(pvals) * numel(Knvals) integrations (500 with the
%   defaults).  Uses PARFOR over Kn if the Parallel Computing Toolbox is
%   available, and falls back to a plain loop otherwise.
%
%   Usage:  startup_paths; fig04_phase_diagram
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 4.

if nargin < 1, opts = struct(); end
pvals  = getdef(opts, 'pvals',  0.025:0.05:0.975);
Knvals = getdef(opts, 'Knvals', -4.9:0.2:-0.1);
N      = getdef(opts, 'N',      500);
T      = getdef(opts, 'T',      1000);
dt     = getdef(opts, 'dt',     1.0);
Kp     = getdef(opts, 'Kp',     0.5);
seed   = getdef(opts, 'seed',   7);
merge  = getdef(opts, 'merge',  true);
doSave = getdef(opts, 'save',   true);

J  = 1;
nP = numel(pvals);
nK = numel(Knvals);

% The four labels the published figure uses, plus the fine-grained unsteady
% split when merge = false.
if merge
    states = {'static async', 'static phase wave', 'polarized', ...
              'static sync', 'unsteady'};
    unsteadySet = {'breathing polarized', 'swirling', 'active bands', ...
                   'unsteady (unclassified)'};
else
    states = {'static async', 'static phase wave', 'polarized', 'static sync', ...
              'breathing polarized', 'swirling', 'active bands', ...
              'unsteady (unclassified)'};
    unsteadySet = {};
end

code = zeros(nK, nP);
Smax = zeros(nK, nP);
Smin = zeros(nK, nP);
Vg   = zeros(nK, nP);

fprintf('fig04: scanning %d x %d = %d runs...\n', nK, nP, nK * nP);
t0 = tic;
parfor a = 1:nK                       %#ok<PFUIX> falls back to for-loop
    Kn      = Knvals(a);
    rowCode = zeros(1, nP);
    rowMax  = zeros(1, nP);
    rowMin  = zeros(1, nP);
    rowV    = zeros(1, nP);
    for b = 1:nP
        out = simulate('N', N, 'T', T, 'dt', dt, 'J', J, ...
                       'p', pvals(b), 'Kp', Kp, 'Kn', Kn, 'seed', seed);
        [label, d] = classify_state(out);
        if ~isempty(unsteadySet) && any(strcmp(unsteadySet, label))
            label = 'unsteady';
        end
        rowCode(b) = find(strcmp(states, label), 1);
        rowMax(b)  = d.Smax;
        rowMin(b)  = d.Smin;
        rowV(b)    = d.V;
    end
    code(a, :) = rowCode;
    Smax(a, :) = rowMax;
    Smin(a, :) = rowMin;
    Vg(a, :)   = rowV;
end
fprintf('fig04: done in %.1f s\n', toc(t0));

% report the label census -- an easy sanity check before looking at the image
fprintf('fig04: label census\n');
for s = 1:numel(states)
    n = sum(code(:) == s);
    if n > 0
        fprintf('   %-20s %5d cells (%.1f%%)\n', states{s}, n, 100 * n / numel(code));
    end
end

D = struct('pvals', pvals, 'Knvals', Knvals, 'states', {states}, ...
           'code', code, 'Smax', Smax, 'Smin', Smin, 'V', Vg, 'Kp', Kp, 'N', N);

% ---- plot ---------------------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 780 560]);
ax  = axes(fig); %#ok<LAXES>
imagesc(ax, pvals, Knvals, code);
set(ax, 'YDir', 'normal');
colormap(ax, lines(numel(states)));
caxis(ax, [0.5, numel(states) + 0.5]);
cb = colorbar(ax, 'Ticks', 1:numel(states), 'TickLabels', states);
cb.FontSize = 9;
hold(ax, 'on');

% analytical boundaries (Sec. IV)
pp = linspace(0.5, 1, 400);                    % the boundary only exists for p >= 1/2
plot(ax, pp, polarized_critical_kn(J, Kp, pp), 'k-',  'LineWidth', 2);   % Eq. (30)
yline(ax, -J,  'k-',  'LineWidth', 2);                                   % Eq. (31)
xline(ax, 0.5, 'k--', 'LineWidth', 1.5);                                 % Eq. (29)
[pLim, kLim] = cell_limits(pvals, Knvals);
kk = linspace(kLim(1), min(kLim(2), -J), 400); % p_s < 0 above Kn = -J
plot(ax, async_critical_p(J, Kp, kk), kk, 'k-.', 'LineWidth', 2);        % Eq. (42)

xlim(ax, pLim);
ylim(ax, kLim);
xlabel(ax, 'p',   'FontSize', 14);
ylabel(ax, 'K_n', 'FontSize', 14);
title(ax, sprintf('Phase diagram, K_p = %.2f, N = %d, T = %d', Kp, N, T));
hold(ax, 'off');

if doSave
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    save(fullfile(outdir, 'fig04_data.mat'), 'D');
    exportgraphics(fig, fullfile(outdir, 'fig04_phase_diagram.png'), 'Resolution', 200);
end
end

% -------------------------------------------------------------------------
function [pLim, kLim] = cell_limits(pvals, Knvals)
% Axis limits at the outer cell edges, so the image is not cropped by half a
% cell on each side (imagesc places values at cell centres).
dp = 0; dk = 0;
if numel(pvals)  > 1, dp = (pvals(end)  - pvals(1))  / (numel(pvals)  - 1) / 2; end
if numel(Knvals) > 1, dk = (Knvals(end) - Knvals(1)) / (numel(Knvals) - 1) / 2; end
pLim = [min(pvals) - dp, max(pvals) + dp];
kLim = [min(Knvals) - dk, max(Knvals) + dk];
end

% -------------------------------------------------------------------------
function v = getdef(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
