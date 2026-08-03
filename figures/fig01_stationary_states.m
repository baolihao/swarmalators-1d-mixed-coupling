function fig01_stationary_states(saveFig)
%FIG01_STATIONARY_STATES Reproduce Fig. 1: the four stationary states.
%
%   Scatter plots of the four static states on the unit circle
%   (x1, x2) = (cos x, sin x), swarmalators coloured by phase, with the
%   rainbow order parameters W± overlaid.
%
%   Parameters (from the Fig. 1 caption), all with J = 1, N = 500, dt = 0.1:
%     (a) static sync        (Kn, Kp, p) = (-0.5, 0.5, 1.0),  T = 100
%     (b) polarized          (Kn, Kp, p) = (-0.5, 0.5, 0.8),  T = 1000
%     (c) static phase wave  (Kn, Kp, p) = (-0.5, 0.5, 0.2),  T = 100
%     (d) static async       (Kn, Kp, p) = (-3.0, 0.5, 0.1),  T = 100
%
%   Usage:  startup_paths; fig01_stationary_states
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 1.

if nargin < 1, saveFig = true; end

cases = { ...
    struct('name','(a) static sync',       'p',1.0, 'Kp',0.5, 'Kn',-0.5, 'T',100 ), ...
    struct('name','(b) polarized',         'p',0.8, 'Kp',0.5, 'Kn',-0.5, 'T',1000), ...
    struct('name','(c) static phase wave', 'p',0.2, 'Kp',0.5, 'Kn',-0.5, 'T',100 ), ...
    struct('name','(d) static async',      'p',0.1, 'Kp',0.5, 'Kn',-3.0, 'T',100 )};

fig = figure('Color', 'w', 'Position', [100 100 900 850]);
for c = 1:numel(cases)
    C   = cases{c};
    out = simulate('N', 500, 'T', C.T, 'dt', 0.1, 'J', 1, ...
                   'p', C.p, 'Kp', C.Kp, 'Kn', C.Kn, 'seed', 1);

    [~, ~, Wp, Wm] = order_parameters(out.x(:, end), out.theta(:, end));
    [label, d]     = classify_state(out);

    ax = subplot(2, 2, c, 'Parent', fig);
    plot_ring(out.x, out.theta, Wp, Wm, ax);
    title(ax, sprintf('%s\np=%.1f, K_p=%.1f, K_n=%.1f  |  S_{max}=%.2f, S_{min}=%.2f', ...
                      C.name, C.p, C.Kp, C.Kn, d.Smax, d.Smin), 'FontSize', 10);

    fprintf('%-22s -> %-20s Smax=%.3f Smin=%.3f V=%.2e\n', ...
            C.name, label, d.Smax, d.Smin, d.V);
end

if saveFig
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    exportgraphics(fig, fullfile(outdir, 'fig01_stationary_states.png'), 'Resolution', 200);
end
end
