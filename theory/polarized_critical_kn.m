function [Kn_sn, Kn_hopf] = polarized_critical_kn(J, Kp, p)
%POLARIZED_CRITICAL_KN Critical Kn curves bounding the polarized state.
%
%   [Kn_sn, Kn_hopf] = POLARIZED_CRITICAL_KN(J, Kp, p)
%
%   Solves Eqs. (27)-(28) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214
%   (2023) for Kn.  With J = 1 these reduce to Eqs. (30)-(31):
%
%       Kn_sn   = -(q/p) Kp      (degenerate saddle-node, q = 1 - p)
%       Kn_hopf = -J             (degenerate Hopf; = -1 when J = 1)
%
%   These are the black curves overlaid on the phase diagram in Fig. 4 and the
%   dotted lines in Fig. 3.
%
%   INPUTS
%     J, Kp - scalars
%     p     - scalar or array of conformist fractions
%
%   OUTPUTS
%     Kn_sn   - same size as p; saddle-node boundary.  NaN where p = 0.
%     Kn_hopf - scalar -J
%
%   See also POLARIZED_STABILITY, SYNC_STABILITY, ASYNC_CRITICAL_P.

q = 1 - p;

Kn_sn      = -(q ./ p) .* Kp;
Kn_sn(p == 0) = NaN;

Kn_hopf = -J;
end
