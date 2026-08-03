function R = fig07_gaussian_couplings(opts)
%FIG07_GAUSSIAN_COUPLINGS Reproduce Fig. 7: other coupling distributions.
%
%   R = FIG07_GAUSSIAN_COUPLINGS(opts)
%
%   Sec. V of the paper checks that the double-delta distribution of Eq. (3)
%   is not special: the same collective states appear when K is drawn from
%
%     (a) a single Gaussian        h(K) ~ N(mu, sigma),  sigma = 0.5
%     (b) a mixture of Gaussians   h(K) ~ p N(Kp, sigma) + (1-p) N(Kn, sigma)
%                                  with (Kp, Kn, sigma) = (-2, 1, 0.5)
%
%   Simulation parameters (Fig. 7 caption): (J, T, dt, N) = (1, 2000, 0.5, 500).
%
%   NOTE ON PANEL (a)
%   A single Gaussian has no p, so panel (a) is swept over the MEAN mu instead
%   -- this is the natural analogue, since the async boundary Eq. (41) depends
%   on K only through <K>, and predicts incoherence for <K> = mu < -J.  That
%   boundary is drawn as a dotted line.  The caption also notes that
%   (mu, sigma) = (-0.5, 0.1) gives a static phase wave and that
%   (p, Kp, sigma) = (0, 2, 0.1) gives static sync in the mixture case; both
%   are checked and printed to the console.
%
%   NOTE ON PANEL (b) LABELS
%   The caption writes (Kp, Kn, sigma) = (-2, 1, 0.5), i.e. with the signs of
%   Kp and Kn swapped relative to their definitions in Eq. (3) (Kp > 0 > Kn).
%   This script uses Kp = 1, Kn = -2 so that p remains the CONFORMIST
%   fraction, consistent with every other figure.
%
%   OPTIONS (struct, all optional)
%     .muvals [-3:0.15:1]  means for panel (a)
%     .pvals  [0:0.05:1]   conformist fractions for panel (b)
%     .N [500]  .T [2000]  .dt [0.5]  .sigma [0.5]  .Kp [1]  .Kn [-2]
%     .seed [11]  .save [true]
%
%   Usage:  startup_paths; fig07_gaussian_couplings
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 7.

if nargin < 1, opts = struct(); end
muvals = getdef(opts, 'muvals', -3:0.15:1);
pvals  = getdef(opts, 'pvals',  0:0.05:1);
N      = getdef(opts, 'N',      500);
T      = getdef(opts, 'T',      2000);
dt     = getdef(opts, 'dt',     0.5);
sigma  = getdef(opts, 'sigma',  0.5);
Kp     = getdef(opts, 'Kp',     1);
Kn     = getdef(opts, 'Kn',    -2);
seed   = getdef(opts, 'seed',   11);
doSave = getdef(opts, 'save',   true);

J = 1;

% ---- panel (a): single Gaussian, swept over mu --------------------------
aMax = zeros(size(muvals)); aMin = zeros(size(muvals)); aV = zeros(size(muvals));
for i = 1:numel(muvals)
    out = simulate('N', N, 'T', T, 'dt', dt, 'J', J, 'dist', 'gaussian', ...
                   'mu', muvals(i), 'sigma', sigma, 'seed', seed);
    [aMax(i), aMin(i), aV(i)] = tailstats(out);
end

% ---- panel (b): mixture of Gaussians, swept over p ----------------------
bMax = zeros(size(pvals)); bMin = zeros(size(pvals)); bV = zeros(size(pvals));
for i = 1:numel(pvals)
    out = simulate('N', N, 'T', T, 'dt', dt, 'J', J, 'dist', 'mixed_gaussian', ...
                   'p', pvals(i), 'Kp', Kp, 'Kn', Kn, 'sigma', sigma, 'seed', seed);
    [bMax(i), bMin(i), bV(i)] = tailstats(out);
end

R = struct('mu', muvals, 'aSmax', aMax, 'aSmin', aMin, 'aV', aV, ...
           'p',  pvals,  'bSmax', bMax, 'bSmin', bMin, 'bV', bV, ...
           'sigma', sigma, 'Kp', Kp, 'Kn', Kn, 'N', N, 'T', T);

% ---- the two special points mentioned in the caption --------------------
o1 = simulate('N', N, 'T', T, 'dt', dt, 'dist', 'gaussian', ...
              'mu', -0.5, 'sigma', 0.1, 'seed', seed);
fprintf('caption check: gaussian (mu,sigma)=(-0.5,0.1)      -> %s\n', classify_state(o1));
o2 = simulate('N', N, 'T', T, 'dt', dt, 'dist', 'mixed_gaussian', ...
              'p', 0, 'Kp', 2, 'Kn', 2, 'sigma', 0.1, 'seed', seed);
fprintf('caption check: mixed (p,Kp,sigma)=(0,2,0.1)        -> %s\n', classify_state(o2));

% ---- plot ---------------------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 1200 450]);

ax = subplot(1, 2, 1, 'Parent', fig); hold(ax, 'on');
plot(ax, muvals, aMax, 'o-', 'Color', [0 0.20 0.90], 'MarkerSize', 3, 'DisplayName', 'S_{max}');
plot(ax, muvals, aMin, 'o-', 'Color', [0.90 0.10 0.10], 'MarkerSize', 3, 'DisplayName', 'S_{min}');
plot(ax, muvals, aV,   '-',  'Color', [0 0.6 0], 'LineWidth', 2, 'DisplayName', 'V');
xline(ax, -J, 'k:', 'LineWidth', 2, 'DisplayName', '\langle K\rangle = -J (Eq. 41)');
xlabel(ax, '\mu', 'FontSize', 14); ylim(ax, [-0.02 1.05]);
title(ax, sprintf('(a) single Gaussian, \\sigma = %.1f', sigma));
legend(ax, 'Location', 'best', 'FontSize', 8); box(ax, 'on'); hold(ax, 'off');

ax = subplot(1, 2, 2, 'Parent', fig); hold(ax, 'on');
plot(ax, pvals, bMax, 'o-', 'Color', [0 0.20 0.90], 'MarkerSize', 3, 'DisplayName', 'S_{max}');
plot(ax, pvals, bMin, 'o-', 'Color', [0.90 0.10 0.10], 'MarkerSize', 3, 'DisplayName', 'S_{min}');
plot(ax, pvals, bV,   '-',  'Color', [0 0.6 0], 'LineWidth', 2, 'DisplayName', 'V');
xline(ax, async_critical_p(J, Kp, Kn), 'k:', 'LineWidth', 2, 'DisplayName', 'p_{async} (Eq. 42)');
xlabel(ax, 'p', 'FontSize', 14); ylim(ax, [-0.02 1.05]);
title(ax, sprintf('(b) mixed Gaussian, (K_p, K_n, \\sigma) = (%g, %g, %.1f)', Kp, Kn, sigma));
legend(ax, 'Location', 'best', 'FontSize', 8); box(ax, 'on'); hold(ax, 'off');

if doSave
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    save(fullfile(outdir, 'fig07_data.mat'), 'R');
    exportgraphics(fig, fullfile(outdir, 'fig07_gaussian_couplings.png'), 'Resolution', 200);
end
end

% -------------------------------------------------------------------------
function [sMax, sMin, V] = tailstats(out)
[a, b] = order_parameters(out.x, out.theta);
nt = numel(a);
k0 = max(1, nt - floor(0.1 * nt) + 1);
sMax = mean(a(k0:end));
sMin = mean(b(k0:end));
V    = mean_velocity(out.x, out.theta, out.J, 0.1);
end

% -------------------------------------------------------------------------
function v = getdef(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
