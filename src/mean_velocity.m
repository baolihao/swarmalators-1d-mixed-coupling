function [V, vt] = mean_velocity(x, theta, J, tailFrac)
%MEAN_VELOCITY Time- and population-averaged speed V.
%
%   [V, vt] = MEAN_VELOCITY(x, theta, J, tailFrac)
%
%   Implements Eq. (4b) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214
%   (2023):
%
%       V = (1/N) sum_j < |xdot_j| >_t
%
%   where xdot is evaluated from Eq. (1) with nu = 0 (V measures the residual
%   motion in the co-moving frame, so the natural frequency is excluded).
%
%   INPUTS
%     x, theta - N-by-nt trajectories
%     J        - N-by-1 or scalar spatial coupling (default 1)
%     tailFrac - fraction of the trajectory, measured from the end, over
%                which to time-average (default 0.1, i.e. the last 10% of
%                snapshots, matching the caption of Fig. 3)
%
%   OUTPUTS
%     V  - scalar
%     vt - 1-by-nt instantaneous (1/N) sum_j |xdot_j|, useful for time series
%
%   V = 0 identifies the four static states; V > 0 the three unsteady ones.
%
%   See also ORDER_PARAMETERS, ROTATION_FRACTIONS.

if nargin < 3 || isempty(J),        J        = 1;   end
if nargin < 4 || isempty(tailFrac), tailFrac = 0.1; end

[N, nt] = size(x);
if isscalar(J), J = J * ones(N, 1); end

% xdot via the exact O(N) mean-field form (see swarmalator_rhs)
xi  = x + theta;
eta = x - theta;

Wp = mean(exp(1i * xi),  1);   % 1-by-nt
Wm = mean(exp(1i * eta), 1);

a = imag(exp(-1i * xi)  .* Wp);   % N-by-nt (implicit expansion)
b = imag(exp(-1i * eta) .* Wm);

xdot = (J / 2) .* (a + b);

vt = mean(abs(xdot), 1);          % 1-by-nt

k0 = max(1, nt - floor(tailFrac * nt) + 1);
V  = mean(vt(k0:end));
end
