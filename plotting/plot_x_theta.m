function [ax, hConf, hCont] = plot_x_theta(x, theta, isConformist, k, ax)
%PLOT_X_THETA Scatter plot in the (x, theta) plane.
%
%   [ax, hConf, hCont] = PLOT_X_THETA(x, theta, isConformist, k, ax)
%
%   Returns the axes plus the two scatter handles (conformists, contrarians)
%   so that callers such as ANIMATE_X_THETA can update the data in place.
%
%   Produces the representation used in Figs. 2 and 5 (top row) of Hao, Zhong
%   & O'Keeffe, Phys. Rev. E 108, 064214 (2023): conformists (coupling Kp) in
%   blue, contrarians (coupling Kn) in red.
%
%   INPUTS
%     x, theta     - N-by-nt trajectories (or an N-by-1 snapshot)
%     isConformist - N-by-1 logical mask (out.isConformist from SIMULATE)
%     k            - snapshot index to draw; default is the last column
%     ax           - optional target axes
%
%   Requires no toolboxes.
%
%   See also PLOT_RING, ANIMATE_X_THETA.

if nargin < 4 || isempty(k), k = size(x, 2); end
if nargin < 5 || isempty(ax), ax = gca; end

xs  = mod(x(:, k),     2*pi);
ths = mod(theta(:, k), 2*pi);

if nargin < 3 || isempty(isConformist)
    isConformist = true(size(xs));
end
isConformist = logical(isConformist(:));

hold(ax, 'on');
hConf = scatter(ax, xs( isConformist), ths( isConformist), 18, 'filled', ...
                'MarkerFaceColor', [0 0.20 0.90], 'DisplayName', 'conformists (K_p)');
hCont = scatter(ax, xs(~isConformist), ths(~isConformist), 18, 'filled', ...
                'MarkerFaceColor', [0.90 0.10 0.10], 'DisplayName', 'contrarians (K_n)');

xlim(ax, [0 2*pi]);
ylim(ax, [0 2*pi]);
xlabel(ax, '$x$',      'Interpreter', 'latex', 'FontSize', 18);
ylabel(ax, '$\theta$', 'Interpreter', 'latex', 'FontSize', 18);
set(ax, 'XTick', 0:pi:2*pi, 'XTickLabel', {'0', '\pi', '2\pi'});
set(ax, 'YTick', 0:pi:2*pi, 'YTickLabel', {'0', '\pi', '2\pi'});
box(ax, 'on');
hold(ax, 'off');
end
