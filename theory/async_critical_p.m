function [p_s, stable] = async_critical_p(J, Kp, Kn, p)
%ASYNC_CRITICAL_P Stability boundary of the static async (incoherent) state.
%
%   [p_s, stable] = ASYNC_CRITICAL_P(J, Kp, Kn, p)
%
%   Implements Eqs. (41)-(42) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108,
%   064214 (2023).  Perturbing the uniform density rho_0 = (2 pi)^-2 gives the
%   critical mean coupling
%
%       <K>_c = -J
%
%   For the double-delta distribution <K> = p Kp + (1 - p) Kn, so incoherence
%   loses stability at
%
%       p_s = -(J + Kn) / (Kp - Kn)
%
%   which for J = 1 is Eq. (42), p_s = (1 + Kn)/(Kn - Kp).  The async state is
%   stable for p < p_s.  This is one of the black lines in Fig. 4 and the
%   dotted line in Fig. 3.
%
%   INPUTS
%     J, Kp, Kn - scalars (arrays of compatible size also work)
%     p         - optional; if given, the second output reports whether the
%                 async state is stable at that p
%
%   OUTPUTS
%     p_s    - critical conformist fraction
%     stable - logical, true where p < p_s (empty if p not supplied)
%
%   See also POLARIZED_STABILITY, SYNC_STABILITY.

p_s = -(J + Kn) ./ (Kp - Kn);

if nargin >= 4 && ~isempty(p)
    stable = p < p_s;
else
    stable = [];
end
end
