function R = fig06_rotation_fractions(opts)
%FIG06_ROTATION_FRACTIONS Reproduce Fig. 6: fractions of rotations versus p.
%
%   R = FIG06_ROTATION_FRACTIONS(opts)
%
%   The three unsteady states are hard to tell apart from the order parameters
%   alone.  Sec. III.E introduces two binary indicators per swarmalator,
%   delta_x and delta_theta, set to 1 when that swarmalator completes a full
%   rotation (0 -> 2pi) in x or theta respectively.  Plotting the population
%   fractions against p separates the states:
%
%       breathing polarized   both fractions 0
%       active bands          both fractions 1
%       swirling              one fraction 1, the other < 1
%       static polarized      both fractions 0, and the order parameters
%                             become steady (Smin -> |2p-1|)
%
%   Parameters (Fig. 6 caption): (Kp, Kn) = (1.5, -0.6), (T, N, J, dt) =
%   (2000, 600, 1, 0.1); first 30% of the data dropped.
%
%   The dotted line is the analytical polarized boundary
%       p_pol = max(1/2, Kp/(Kp - Kn))
%   from Eqs. (27) and (29).  With these couplings p_pol = 1.5/2.1 = 0.714.
%
%   CAVEAT ON LABELLING
%   The model is nearly symmetric under x <-> theta, so which indicator
%   saturates first in the swirling state is a matter of convention.  Our runs
%   give f_theta = 1 with f_x < 1 in the swirling window, the mirror image of
%   the assignment drawn in the published figure; the region structure is the
%   same.  See ROTATION_FRACTIONS.
%
%   OPTIONS (struct, all optional)
%     .pvals [0.05:0.05:1]  .N [600]  .T [2000]  .dt [0.5]
%     .Kp [1.5]  .Kn [-0.6]  .seed [4]  .mode ['range']  .save [true]
%
%   Usage:  startup_paths; fig06_rotation_fractions
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 6.

if nargin < 1, opts = struct(); end
pvals  = getdef(opts, 'pvals', 0.05:0.05:1);
N      = getdef(opts, 'N',     600);
T      = getdef(opts, 'T',     2000);
dt     = getdef(opts, 'dt',    0.5);
Kp     = getdef(opts, 'Kp',    1.5);
Kn     = getdef(opts, 'Kn',   -0.6);
seed   = getdef(opts, 'seed',  4);
mode   = getdef(opts, 'mode',  'range');
doSave = getdef(opts, 'save',  true);

J  = 1;
fx  = zeros(size(pvals));
fth = zeros(size(pvals));
sMx = zeros(size(pvals));
sMn = zeros(size(pvals));

for i = 1:numel(pvals)
    out = simulate('N', N, 'T', T, 'dt', dt, 'J', J, ...
                   'p', pvals(i), 'Kp', Kp, 'Kn', Kn, 'seed', seed);
    [fx(i), fth(i)] = rotation_fractions(out.xu, out.thetau, 0.3, mode);
    [a, b]  = order_parameters(out.x, out.theta);
    nt = numel(a); k0 = max(1, nt - floor(0.3*nt) + 1);
    sMx(i) = mean(a(k0:end));
    sMn(i) = mean(b(k0:end));
end

R = struct('p', pvals, 'fx', fx, 'fth', fth, 'Smax', sMx, 'Smin', sMn, ...
           'Kp', Kp, 'Kn', Kn, 'N', N, 'T', T, 'mode', mode);

% ---- plot ---------------------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 800 520]);
ax  = axes(fig); hold(ax, 'on'); %#ok<LAXES>
plot(ax, pvals, fx,  'o-', 'LineWidth', 1.5, 'MarkerSize', 4, ...
     'DisplayName', 'fraction \delta_x = 1');
plot(ax, pvals, fth, 's-', 'LineWidth', 1.5, 'MarkerSize', 4, ...
     'DisplayName', 'fraction \delta_\theta = 1');

p_pol = max(0.5, Kp / (Kp - Kn));
xline(ax, p_pol, 'k:', 'LineWidth', 2, ...
      'DisplayName', sprintf('p_{pol} = %.3f (Eqs. 27, 29)', p_pol));

xlabel(ax, 'p', 'FontSize', 14);
ylabel(ax, 'fraction of rotations', 'FontSize', 13);
ylim(ax, [-0.05 1.1]); xlim(ax, [0 1]);
title(ax, sprintf('(K_p, K_n) = (%.1f, %.1f), N = %d, T = %d, mode = ''%s''', ...
                  Kp, Kn, N, T, mode));
legend(ax, 'Location', 'best', 'FontSize', 9);
box(ax, 'on'); hold(ax, 'off');

if doSave
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    save(fullfile(outdir, 'fig06_data.mat'), 'R');
    exportgraphics(fig, fullfile(outdir, 'fig06_rotation_fractions.png'), 'Resolution', 200);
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
