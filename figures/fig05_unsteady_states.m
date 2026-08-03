function fig05_unsteady_states(saveFig)
%FIG05_UNSTEADY_STATES Reproduce Fig. 5: the three unsteady states.
%
%   Three columns, three rows, exactly as in the paper:
%     row 1  scatter plot in the (x, theta) plane
%     row 2  time series of the order parameters Smax, Smin
%     row 3  (x(t), theta(t)) of a single representative swarmalator
%
%   Parameters (from the Fig. 5 caption), all with N = 500, T = 1000, dt = 0.25:
%     (a) breathing polarized  (p, Kp, Kn) = (0.75, 0.1, -0.7)
%     (b) swirling             (p, Kp, Kn) = (0.60, 1.0, -0.5)
%     (c) active bands         (p, Kp, Kn) = (0.50, 2.0, -0.1)
%
%   IMPORTANT -- the breathing polarized panel
%   At the panel (a) parameters the polarized state is linearly stable but its
%   leading eigenvalue lambda_1 (Eq. 24) is PURELY IMAGINARY, i.e. the state is
%   a centre.  Starting from uniform random initial data you therefore land on
%   an orbit whose breathing amplitude is set by the seed and never decays --
%   most seeds give an amplitude too small to see.  To make the panel
%   reproducible this script builds the exact polarized fixed point with
%   POLARIZED_IC and displaces the four clumps by eps = 0.5, which reproduces
%   the amplitude shown in Fig. 5(a)/(d).  Set useSeededIC = false below to
%   revert to plain random initial conditions.
%
%   Usage:  startup_paths; fig05_unsteady_states
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 5.

if nargin < 1, saveFig = true; end

useSeededIC = true;    % see the note above
N  = 500;
T  = 1000;
dt = 0.25;

cases = { ...
    struct('name','(a) breathing polarized', 'p',0.75, 'Kp',0.1, 'Kn',-0.7, 'eps',0.5), ...
    struct('name','(b) swirling',            'p',0.60, 'Kp',1.0, 'Kn',-0.5, 'eps',0  ), ...
    struct('name','(c) active bands',        'p',0.50, 'Kp',2.0, 'Kn',-0.1, 'eps',0  )};

fig = figure('Color', 'w', 'Position', [80 80 1300 900]);

for c = 1:numel(cases)
    C = cases{c};

    args = {'N', N, 'T', T, 'dt', dt, 'J', 1, ...
            'p', C.p, 'Kp', C.Kp, 'Kn', C.Kn, 'seed', 1};
    if useSeededIC && C.eps > 0
        [x0, th0] = polarized_ic(N, C.p, C.eps, 0);
        args = [args, {'x0', x0, 'theta0', th0}]; %#ok<AGROW>
    end
    out = simulate(args{:});

    [Smax, Smin] = order_parameters(out.x, out.theta);
    [label, d]   = classify_state(out);
    fprintf('%-26s -> %-22s Smax=%.3f Smin=%.3f V=%.2e fx=%.2f fth=%.2f\n', ...
            C.name, label, d.Smax, d.Smin, d.V, d.fx, d.fth);

    % --- row 1: (x, theta) snapshot -------------------------------------
    ax = subplot(3, 3, c, 'Parent', fig);
    plot_x_theta(out.x, out.theta, out.isConformist, [], ax);
    title(ax, sprintf('%s\n(p, K_p, K_n) = (%.2f, %.1f, %.1f)', ...
                      C.name, C.p, C.Kp, C.Kn), 'FontSize', 10);

    % --- row 2: order parameter time series ------------------------------
    ax = subplot(3, 3, 3 + c, 'Parent', fig); hold(ax, 'on');
    plot(ax, out.t, Smax, '-', 'Color', [0 0.20 0.90], 'LineWidth', 1);
    plot(ax, out.t, Smin, '-', 'Color', [0.90 0.10 0.10], 'LineWidth', 1);
    xlabel(ax, 't'); ylabel(ax, 'S_{max}, S_{min}');
    ylim(ax, [0 1.05]); box(ax, 'on');
    if c == 1, legend(ax, {'S_{max}', 'S_{min}'}, 'Location', 'best', 'FontSize', 8); end
    hold(ax, 'off');

    % --- row 3: one representative swarmalator ---------------------------
    % pick a contrarian: they are the ones that move in every unsteady state
    idx = find(~out.isConformist, 1, 'last');
    ax  = subplot(3, 3, 6 + c, 'Parent', fig); hold(ax, 'on');
    plot(ax, out.t, mod(out.xu(idx, :),     2*pi), '.', 'MarkerSize', 3);
    plot(ax, out.t, mod(out.thetau(idx, :), 2*pi), '.', 'MarkerSize', 3);
    xlabel(ax, 't'); ylabel(ax, 'x(t), \theta(t)');
    ylim(ax, [0 2*pi]);
    set(ax, 'YTick', 0:pi:2*pi, 'YTickLabel', {'0', '\pi', '2\pi'});
    box(ax, 'on');
    if c == 1, legend(ax, {'x', '\theta'}, 'Location', 'best', 'FontSize', 8); end
    hold(ax, 'off');
end

if saveFig
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    exportgraphics(fig, fullfile(outdir, 'fig05_unsteady_states.png'), 'Resolution', 200);
end
end
