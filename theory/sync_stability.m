function [stable, lambda] = sync_stability(J, Kp, Kn, p, N)
%SYNC_STABILITY Linear stability and spectrum of the static sync state.
%
%   [stable, lambda] = SYNC_STABILITY(J, Kp, Kn, p, N)
%
%   Implements Eqs. (34)-(40) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108,
%   064214 (2023).  The eigenvalues of the Jacobian M_ss are
%
%       lambda_0 = 0                                multiplicity 2
%       lambda_1 = -J                               multiplicity N-1
%       lambda_2 = -[Kp (N - n_p) + Kn n_p] / N     multiplicity 1
%       lambda_3 = -Kp                              multiplicity floor(n_p/2)
%       lambda_4 = -Kn                              multiplicity N-2-floor(n_p/2)
%
%   with n_p = ceil(pN).  The state is stable iff J > 0 and Kn, Kp > 0, which
%   (given Kn < 0 by construction) forces p = 1.  This is the dashed black
%   line in Fig. 3.
%
%   INPUTS
%     J, Kp, Kn, p - scalars
%     N            - system size (default 500; only affects lambda_2 and the
%                    multiplicities)
%
%   OUTPUTS
%     stable - logical scalar
%     lambda - struct with fields .values (5-by-1) and .multiplicity (5-by-1)
%
%   See also POLARIZED_STABILITY, ASYNC_CRITICAL_P.

if nargin < 5 || isempty(N), N = 500; end

n_p = ceil(p * N);

vals = [ 0;
        -J;
        -(Kp * (N - n_p) + Kn * n_p) / N;
        -Kp;
        -Kn ];

mult = [ 2;
         N - 1;
         1;
         floor(n_p / 2);
         N - 2 - floor(n_p / 2) ];

lambda = struct('values', vals, 'multiplicity', mult);

stable = (J > 0) && (Kn > 0) && (Kp > 0);
end
