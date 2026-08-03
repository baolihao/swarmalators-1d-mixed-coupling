function ax = plot_ring(x, theta, Wp, Wm, ax)
%PLOT_RING Scatter the swarmalators on the unit circle, coloured by phase.
%
%   ax = PLOT_RING(x, theta, Wp, Wm, ax)
%
%   Produces the representation used in Fig. 1 of Hao, Zhong & O'Keeffe, Phys.
%   Rev. E 108, 064214 (2023): each swarmalator is drawn at
%   (x1, x2) = (cos x, sin x) on the unit circle and coloured by its phase
%   theta.  The rainbow order parameters W± are overlaid as two large dots
%   inside the disk (blue = the larger, Smax; orange = the smaller, Smin), so
%   their colour does NOT encode a phase.
%
%   INPUTS
%     x, theta - N-by-1 snapshot (if N-by-nt is passed, the last column is used)
%     Wp, Wm   - optional complex scalars W+ and W-.  If omitted they are
%                computed from the snapshot.
%     ax       - optional target axes
%
%   Requires no toolboxes (the original version used SYMS/FIMPLICIT from the
%   Symbolic Math Toolbox and WRAPTO2PI from the Mapping Toolbox).
%
%   See also PLOT_X_THETA, ORDER_PARAMETERS.

if size(x, 2) > 1,     x     = x(:, end);     end
if size(theta, 2) > 1, theta = theta(:, end); end

if nargin < 4 || isempty(Wp) || isempty(Wm)
    [~, ~, Wp, Wm] = order_parameters(x, theta);
end
if nargin < 5 || isempty(ax), ax = gca; end

x     = mod(x,     2*pi);
theta = mod(theta, 2*pi);

hold(ax, 'on');

% unit circle (parametric - no Symbolic Math Toolbox needed)
s = linspace(0, 2*pi, 401);
plot(ax, cos(s), sin(s), 'k-', 'LineWidth', 1);

% swarmalators, coloured by phase
scatter(ax, cos(x), sin(x), 60, theta, 'filled');
if exist('turbo', 'file')     % turbo was added in R2020b
    colormap(ax, turbo);
else
    colormap(ax, hsv);        % also cyclic, appropriate for a phase
end
caxis(ax, [0, 2*pi]);

% rainbow order parameters: bigger magnitude drawn as Smax
if abs(Wp) >= abs(Wm)
    Wmax = Wp; Wmin = Wm;
else
    Wmax = Wm; Wmin = Wp;
end
scatter(ax, real(Wmax), imag(Wmax), 600, 'filled', ...
        'MarkerFaceColor', [0 0.45 0.80]);
text(ax, real(Wmax), imag(Wmax) - 0.13, 'S_{max}', ...
     'FontSize', 12, 'HorizontalAlignment', 'center');
scatter(ax, real(Wmin), imag(Wmin), 600, 'filled', ...
        'MarkerFaceColor', [0.85 0.50 0]);
text(ax, real(Wmin), imag(Wmin) - 0.13, 'S_{min}', ...
     'FontSize', 12, 'HorizontalAlignment', 'center');

axis(ax, 'equal');
xlim(ax, [-1.25 1.25]);
ylim(ax, [-1.25 1.25]);
set(ax, 'XAxisLocation', 'origin', 'YAxisLocation', 'origin', ...
        'XTick', [], 'YTick', []);
xlabel(ax, 'x_1', 'FontSize', 16);
ylabel(ax, 'x_2', 'FontSize', 16);
hold(ax, 'off');
end
