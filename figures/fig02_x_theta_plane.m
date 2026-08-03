function fig02_x_theta_plane(saveFig)
%FIG02_X_THETA_PLANE Reproduce Fig. 2: the four static states in (x, theta).
%
%   Same four runs as FIG01_STATIONARY_STATES, drawn in the (x, theta) plane
%   with conformists (Kp) blue and contrarians (Kn) red.  This representation
%   makes the structure of each state much clearer than the ring plot:
%
%     (a) static sync       two points, all swarmalators on the diagonal
%     (b) polarized         four clumps, alternating blue/red, spaced pi/2
%     (c) static phase wave two lines x = ±theta + C
%     (d) static async      uniform cloud
%
%   Parameters differ from Fig. 1 only in T for the polarized panel (T = 500).
%
%   Usage:  startup_paths; fig02_x_theta_plane
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023), Fig. 2.

if nargin < 1, saveFig = true; end

cases = { ...
    struct('name','(a) static sync',       'p',1.0, 'Kp',0.5, 'Kn',-0.5, 'T',100), ...
    struct('name','(b) polarized',         'p',0.8, 'Kp',0.5, 'Kn',-0.5, 'T',500), ...
    struct('name','(c) static phase wave', 'p',0.2, 'Kp',0.5, 'Kn',-0.5, 'T',100), ...
    struct('name','(d) static async',      'p',0.1, 'Kp',0.5, 'Kn',-3.0, 'T',100)};

fig = figure('Color', 'w', 'Position', [100 100 900 850]);
for c = 1:numel(cases)
    C   = cases{c};
    out = simulate('N', 500, 'T', C.T, 'dt', 0.1, 'J', 1, ...
                   'p', C.p, 'Kp', C.Kp, 'Kn', C.Kn, 'seed', 1);

    ax = subplot(2, 2, c, 'Parent', fig);
    plot_x_theta(out.x, out.theta, out.isConformist, [], ax);
    title(ax, sprintf('%s   (p, K_p, K_n) = (%.1f, %.1f, %.1f)', ...
                      C.name, C.p, C.Kp, C.Kn), 'FontSize', 10);
end

if saveFig
    outdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    exportgraphics(fig, fullfile(outdir, 'fig02_x_theta_plane.png'), 'Resolution', 200);
end
end
