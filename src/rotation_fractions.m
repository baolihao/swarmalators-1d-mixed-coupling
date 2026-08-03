function [fx, fth, dx, dth] = rotation_fractions(xu, thetau, burnFrac, mode)
%ROTATION_FRACTIONS Fractions of swarmalators that complete a full rotation.
%
%   [fx, fth, dx, dth] = ROTATION_FRACTIONS(xu, thetau, burnFrac, mode)
%
%   Implements the rotation indicators of Sec. III.E / Fig. 6 in Hao, Zhong &
%   O'Keeffe, Phys. Rev. E 108, 064214 (2023):
%
%       delta_x_i = 1 if swarmalator i completes a full rotation (0 -> 2pi)
%                     in x over the analysed window, 0 otherwise
%
%   and likewise delta_theta_i for the phase.  These two binary flags separate
%   the three unsteady states, which are otherwise hard to tell apart:
%
%       breathing polarized   fx = 0,  fth = 0
%       swirling              fx = 1,  fth < 1
%       active bands          fx = 1,  fth = 1
%
%   INPUTS
%     xu, thetau - N-by-nt UNWRAPPED trajectories (out.xu / out.thetau from
%                  SIMULATE).  Do not pass the mod-2pi versions: the wrap
%                  destroys the winding information.
%     burnFrac   - fraction of the trajectory to discard as transient
%                  (default 0.3, matching the caption of Fig. 6)
%     mode       - 'range' (default) a rotation is counted when the trajectory
%                           sweeps a full 2pi interval (max - min >= 2pi).
%                           This also counts the back-and-forth excursions of
%                           the swirling state and reproduces the region
%                           structure of Fig. 6 more cleanly.
%                  'net'   a rotation is counted only when the NET
%                           displacement over the window exceeds 2pi
%
%   OUTPUTS
%     fx, fth  - scalars in [0, 1], the fraction of swarmalators with
%                delta_x = 1 and delta_theta = 1
%     dx, dth  - N-by-1 logical per-swarmalator indicators
%
%   See also ORDER_PARAMETERS, MEAN_VELOCITY, CLASSIFY_STATE.

%   NOTE ON LABELLING
%   The model is nearly symmetric under x <-> theta (exactly so when J = K),
%   so which of the two indicators saturates first in the swirling state is a
%   convention.  In our runs the swirling state has fth = 1 with fx < 1, i.e.
%   the mirror image of the assignment drawn in Fig. 6 of the paper.  The
%   region STRUCTURE (both 0 / both 1 / one of the two < 1) is reproduced.
%
if nargin < 3 || isempty(burnFrac), burnFrac = 0.3;     end
if nargin < 4 || isempty(mode),     mode     = 'range'; end

nt = size(xu, 2);
k0 = max(1, floor(burnFrac * nt) + 1);

X  = xu(:,     k0:end);
TH = thetau(:, k0:end);

switch lower(mode)
    case 'net'
        dx  = abs(X(:,end)  - X(:,1))  >= 2*pi;
        dth = abs(TH(:,end) - TH(:,1)) >= 2*pi;
    case 'range'
        dx  = (max(X, [], 2)  - min(X, [], 2))  >= 2*pi;
        dth = (max(TH, [], 2) - min(TH, [], 2)) >= 2*pi;
    otherwise
        error('rotation_fractions:mode', 'mode must be ''net'' or ''range''.');
end

fx  = mean(dx);
fth = mean(dth);
end
