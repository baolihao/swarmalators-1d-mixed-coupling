function [Smax, Smin, Wp, Wm] = order_parameters(x, theta)
%ORDER_PARAMETERS Rainbow order parameters W± and their magnitudes.
%
%   [Smax, Smin, Wp, Wm] = ORDER_PARAMETERS(x, theta)
%
%   Implements Eq. (4a) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214
%   (2023):
%
%       W± = S± exp(i phi±) = (1/N) sum_j exp( i (x_j ± theta_j) )
%
%   and the degeneracy-removing combinations
%
%       Smax = max(S+, S-),   Smin = min(S+, S-).
%
%   INPUTS
%     x, theta - N-by-nt arrays (columns are snapshots in time).  A single
%                N-by-1 snapshot is fine too.
%
%   OUTPUTS
%     Smax, Smin - 1-by-nt real row vectors in [0, 1]
%     Wp, Wm     - 1-by-nt complex row vectors (W+ and W-)
%
%   INTERPRETATION
%     Smax = Smin = 0   incoherent / static async  (x and theta uncorrelated)
%     Smax = 1, Smin = 0  static phase wave        (x = ±theta + C)
%     Smax = 1, 0<Smin<1  polarized state
%     Smax = Smin = 1     static sync
%
%   See also MEAN_VELOCITY, ROTATION_FRACTIONS, CLASSIFY_STATE.

Wp = mean(exp(1i * (x + theta)), 1);
Wm = mean(exp(1i * (x - theta)), 1);

Sp = abs(Wp);
Sm = abs(Wm);

Smax = max(Sp, Sm);
Smin = min(Sp, Sm);
end
