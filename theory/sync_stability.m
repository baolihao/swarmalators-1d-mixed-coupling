function [stable, lambda] = sync_stability(J, Kp, Kn, p, N)
%SYNC_STABILITY Linear stability and spectrum of the static sync state.
%
%   [stable, lambda] = SYNC_STABILITY(J, Kp, Kn, p, N)
%
%   Linearizes Eqs. (1)-(2) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108,
%   064214 (2023) about the static sync state x_i = x*, theta_i = theta*
%   (cf. Eqs. 34-40).  At this state the x- and theta-perturbations decouple:
%
%       d(dx)/dt     = J (P - I) dx,            P = (1/N) ones(N)
%       d(dtheta)/dt = diag(K) (P - I) dtheta
%
%   With n_p conformists (K = Kp) and n_n = N - n_p contrarians (K = Kn) the
%   2N eigenvalues are
%
%       lambda_0 = 0                                 multiplicity 2
%       lambda_1 = -J                                multiplicity N-1
%       lambda_2 = -(Kp n_n + Kn n_p) / N            multiplicity 1
%       lambda_3 = -Kp                               multiplicity n_p - 1
%       lambda_4 = -Kn                               multiplicity n_n - 1
%
%   lambda_2 belongs to the mode that moves the two groups rigidly against
%   each other.  If one group is empty (p = 0 or p = 1) that mode does not
%   exist and the theta block is simply {0, -K (multiplicity N-1)}; in
%   particular for p = 1 the value of Kn is irrelevant.
%
%   n_p = floor(p N), the same count SAMPLE_COUPLINGS uses in the simulations.
%   The spectrum is checked against a finite-difference Jacobian of the
%   pairwise right-hand side in tests/test_sync_spectrum.m.
%
%   The state is linearly stable iff every eigenvalue other than the two
%   neutral translation modes is negative.  Since Kn < 0, n_n >= 2 always
%   gives lambda_4 > 0, so in the continuum limit sync is stable only at
%   p = 1 (with J, Kp > 0).  For finite N a single contrarian (n_n = 1) is
%   tolerated when lambda_2 < 0, i.e. Kp + (N-1) Kn > 0.  This is the dashed
%   black line in Fig. 3.
%
%   INPUTS
%     J, Kp, Kn, p - scalars
%     N            - system size (default 500)
%
%   OUTPUTS
%     stable - logical scalar
%     lambda - struct with fields .values (5-by-1) and .multiplicity (5-by-1);
%              entries with multiplicity 0 do not occur in the spectrum
%
%   See also POLARIZED_STABILITY, ASYNC_CRITICAL_P, SAMPLE_COUPLINGS.

if nargin < 5 || isempty(N), N = 500; end

n_p = floor(p * N);
n_n = N - n_p;

if n_n == 0
    mult = [2; N - 1; 0; N - 1; 0];
elseif n_p == 0
    mult = [2; N - 1; 0; 0; N - 1];
else
    mult = [2; N - 1; 1; n_p - 1; n_n - 1];
end

vals = [ 0;
        -J;
        -(Kp * n_n + Kn * n_p) / N;
        -Kp;
        -Kn ];

lambda = struct('values', vals, 'multiplicity', mult);

nonNeutral = mult > 0;
nonNeutral(1) = false;            % the two translation modes are neutral
stable = all(vals(nonNeutral) < 0);
end
