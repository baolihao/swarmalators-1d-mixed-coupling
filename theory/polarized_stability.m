function [stable, cond] = polarized_stability(J, Kp, Kn, p)
%POLARIZED_STABILITY Linear stability of the polarized state.
%
%   [stable, cond] = POLARIZED_STABILITY(J, Kp, Kn, p)
%
%   Implements Eqs. (27)-(29) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108,
%   064214 (2023).  The polarized state is linearly stable iff
%
%       J (q Kp + p Kn) < 0        (saddle-node condition, from lambda_1)
%       J + Kn          > 0        (Hopf condition,        from lambda_3)
%       p              >= 1/2
%
%   with q = 1 - p.  Inputs may be arrays of compatible size; the result is
%   returned elementwise.
%
%   OUTPUTS
%     stable - logical array
%     cond   - struct of the three individual conditions (.saddle, .hopf, .p)
%
%   See also POLARIZED_CRITICAL_KN, SYNC_STABILITY, ASYNC_CRITICAL_P.

q = 1 - p;

cond.saddle = J .* (q .* Kp + p .* Kn) < 0;
cond.hopf   = (J + Kn) > 0;
cond.p      = p >= 0.5;

stable = cond.saddle & cond.hopf & cond.p;
end
