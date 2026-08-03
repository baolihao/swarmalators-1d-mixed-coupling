function animate_x_theta(out, filename, opts)
%ANIMATE_X_THETA Animate the (x, theta) plane and optionally write a GIF.
%
%   ANIMATE_X_THETA(out, filename, opts)
%
%   Reproduces the Supplemental Movies of Hao, Zhong & O'Keeffe, Phys. Rev. E
%   108, 064214 (2023): conformists blue, contrarians red, animated in the
%   (x, theta) plane.
%
%   INPUTS
%     out      - struct returned by SIMULATE
%     filename - output GIF path.  Pass '' or omit to animate on screen only.
%     opts     - optional struct:
%                .stride    [1]    draw every stride-th frame
%                .delay     [0.05] GIF frame delay in seconds
%                .startFrac [0]    skip this fraction of the run as transient
%                .title     ['']   figure title
%
%   NOTE
%   Unlike the original script this does not hard-code 'animation.gif', does
%   not call PAUSE on every frame, and skips the GIF-writing branch entirely
%   when no filename is given -- so it is usable for quick on-screen checks.
%
%   EXAMPLE
%     out = simulate('p', 0.6, 'Kp', 1, 'Kn', -0.5, 'T', 500, 'dt', 0.25);
%     animate_x_theta(out, 'results/swirling.gif', struct('stride', 2));
%
%   See also PLOT_X_THETA, SIMULATE.

if nargin < 2, filename = ''; end
if nargin < 3, opts = struct(); end
stride    = getdef(opts, 'stride',    1);
delay     = getdef(opts, 'delay',     0.05);
startFrac = getdef(opts, 'startFrac', 0);
ttl       = getdef(opts, 'title',     '');

nt     = size(out.x, 2);
frames = (max(1, floor(startFrac * nt)) : stride : nt);

fig = figure('Color', 'w');
ax  = axes(fig); %#ok<LAXES>
[~, hBlue, hRed] = plot_x_theta(out.x, out.theta, out.isConformist, frames(1), ax);
if ~isempty(ttl), title(ax, ttl); end
drawnow;

writeGif = ~isempty(filename);
if writeGif
    d = fileparts(filename);
    if ~isempty(d) && ~exist(d, 'dir'), mkdir(d); end
end

conf = logical(out.isConformist(:));
for n = 1:numel(frames)
    k  = frames(n);
    xs = mod(out.x(:, k),     2*pi);
    ts = mod(out.theta(:, k), 2*pi);

    set(hBlue, 'XData', xs( conf), 'YData', ts( conf));
    set(hRed,  'XData', xs(~conf), 'YData', ts(~conf));
    drawnow limitrate;

    if writeGif
        frame        = getframe(fig);
        [imind, cm]  = rgb2ind(frame2im(frame), 256);
        if n == 1
            imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', delay);
        else
            imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', delay);
        end
    end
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
