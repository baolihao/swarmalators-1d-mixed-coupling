function R = fig03_order_parameters_vs_p(opts)
%FIG03_ORDER_PARAMETERS_VS_P Reproduce Fig. 3: Smax, Smin, V versus p.
%
%   R = FIG03_ORDER_PARAMETERS_VS_P(opts)
%
%   Sweeps the conformist fraction p for three values of Kn at fixed Kp = 0.5
%   and plots the asymptotic order parameters together with the analytical
%   boundaries:
%
%     (a) Kn = -2.00   static async  ->  unsteady
%     (b) Kn = -0.80   phase wave    ->  polarized
%     (c) Kn = -0.25   phase wave    ->  unsteady  ->  polarized
%
%   ANALYTICAL LINES OVERLAID
%     p_async = -(J + Kn)/(Kp - Kn)          Eq. (42), ASYNC_CRITICAL_P
%     p_pol   = max(1/2, Kp/(Kp - Kn))       Eqs. (27) & (29) solved for p
%     Smin    = |2p - 1| on the polarized branch (dashed grey)
%
%   The last identity is a useful check that is not stated explicitly in the
%   paper: at the polarized fixed point eta_i = x_i - theta_i is the same for
%   every swarmalator (so S- = 1) while xi_i = x_i + theta_i takes two values
%   pi apart, split p : q between conformists and contrarians, giving
%   S+ = |p - q| = |2p - 1|.  Numerics reproduce this to three decimals.
%
%   OPTIONS (struct, all optional)
%     .pvals  [0:0.02:1] grid of conformist fractions
%     .N      [500]      system size
%     .T      [1000]     integration time
%     .dt     [0.5]      output sampling (only the tail is used, so this can
%                        be much coarser than the 0.1 quoted in the paper)
%     .Kp     [0.5]
%     .Kns    [-2, -0.8, -0.25]
%     .seed   [2]
%     .save   [true]
%
%   OUTPUT
%     R - struct array with fields .Kn .p .Smax .Smin .V, also saved to
%         results/fig03_data.mat
%
%   RUNTIME warning: 3 x numel(pvals) integrations.  With the defaults that is
%   153 runs of N = 500 to T = 1000.  Reduce pvals for a quick look.
%
%   Usage:  startup_paths; fig03_order_parameters_vs_p
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 3.

if nargin < 1, opts = struct(); end
pvals = getdef(opts, 'pvals', 0:0.02:1);
N     = getdef(opts, 'N',     500);
T     = getdef(opts, 'T',     1000);
dt    = getdef(opts, 'dt',    0.5);
Kp    = getdef(opts, 'Kp',    0.5);
Kns   = getdef(opts, 'Kns',   [-2, -0.8, -0.25]);
seed  = getdef(opts, 'seed',  2);
doSave = getdef(opts, 'save', true);

J = 1;
R = struct('Kn', {}, 'p', {}, 'Smax', {}, 'Smin', {}, 'V', {});

fig = figure('Color', 'w', 'Position', [100 100 1400 400]);

for c = 1:numel(Kns)
    Kn   = Kns(c);
    Smax = zeros(size(pvals));
    Smin = zeros(size(pvals));
    V    = zeros(size(pvals));

    for i = 1:numel(pvals)
        out = simulate('N', N, 'T', T, 'dt', dt, 'J', J, ...
                       'p', pvals(i), 'Kp', Kp, 'Kn', Kn, 'seed', seed);
        [sM, sm] = order_parameters(out.x, out.theta);
        nt = numel(sM);
        k0 = max(1, nt - floor(0.1 * nt) + 1);   % last 10%, per the caption
        Smax(i) = mean(sM(k0:end));
        Smin(i) = mean(sm(k0:end));
        V(i)    = mean_velocity(out.x, out.theta, out.J, 0.1);
    end

    R(c) = struct('Kn', Kn, 'p', pvals, 'Smax', Smax, 'Smin', Smin, 'V', V);

    % ---- plot ----------------------------------------------------------
    ax = subplot(1, numel(Kns), c, 'Parent', fig); hold(ax, 'on');
    plot(ax, pvals, Smax, 'o-', 'Color', [0 0.20 0.90], ...
         'MarkerFaceColor', [0 0.20 0.90], 'MarkerSize', 3, 'DisplayName', 'S_{max}');
    plot(ax, pvals, Smin, 'o-', 'Color', [0.90 0.10 0.10], ...
         'MarkerFaceColor', [0.90 0.10 0.10], 'MarkerSize', 3, 'DisplayName', 'S_{min}');
    plot(ax, pvals, V, '-', 'Color', [0 0.6 0], 'LineWidth', 2, 'DisplayName', 'V');

    % analytical boundaries
    p_async = async_critical_p(J, Kp, Kn);
    p_pol   = max(0.5, Kp / (Kp - Kn));
    if p_async > 0 && p_async < 1
        xline(ax, p_async, 'k:', 'LineWidth', 1.5, 'DisplayName', 'p_{async} (Eq. 42)');
    end
    if (J + Kn) > 0 && p_pol > 0 && p_pol < 1
        xline(ax, p_pol, 'k--', 'LineWidth', 1.5, 'DisplayName', 'p_{pol} (Eq. 27,29)');
    end
    pb = pvals(pvals >= p_pol);
    if (J + Kn) > 0 && ~isempty(pb)
        plot(ax, pb, abs(2*pb - 1), '-', 'Color', [0.5 0.5 0.5], ...
             'LineWidth', 1.2, 'DisplayName', 'S_{min} = |2p-1|');
    end

    xlabel(ax, 'p', 'FontSize', 14);
    ylim(ax, [-0.02 1.05]); xlim(ax, [0 1]);
    title(ax, sprintf('(%c)  K_n = %.2f,  K_p = %.2f', 'a' + c - 1, Kn, Kp));
    if c == 1, legend(ax, 'Location', 'northwest', 'FontSize', 8); end
    box(ax, 'on'); hold(ax, 'off');
end

if doSave
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    save(fullfile(outdir, 'fig03_data.mat'), 'R');
    exportgraphics(fig, fullfile(outdir, 'fig03_order_parameters_vs_p.png'), 'Resolution', 200);
end
end

% -------------------------------------------------------------------------
function v = getdef(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
