function test_rhs_equivalence()
%TEST_RHS_EQUIVALENCE Check the O(N) RHS against the naive O(N^2) one.
%
%   SWARMALATOR_RHS uses the exact identities
%       sin(x_j-x_i) cos(th_j-th_i) = 1/2 [ sin(xi_j-xi_i) + sin(eta_j-eta_i) ]
%       sin(th_j-th_i) cos(x_j-x_i) = 1/2 [ sin(xi_j-xi_i) - sin(eta_j-eta_i) ]
%   to collapse the double sums of Eqs. (1)-(2) into mean fields.  This test
%   confirms that it agrees with the literal transcription
%   SWARMALATOR_RHS_PAIRWISE to machine precision, for random states and
%   heterogeneous couplings.
%
%   Usage:  startup_paths; test_rhs_equivalence

rng(0);
tolerance = 1e-12;
worst     = 0;

for N = [10, 137, 500]
    for trial = 1:5
        x  = 2*pi * rand(N, 1);
        th = 2*pi * rand(N, 1);
        y  = [x; th];

        J  = 0.5 + rand(N, 1);          % heterogeneous J_i
        K  = 4 * rand(N, 1) - 2;        % heterogeneous K_i, mixed sign
        nu = 0.3;  om = -0.7;

        f1 = swarmalator_rhs(0, y, J, K, nu, om);
        f2 = swarmalator_rhs_pairwise(0, y, J, K, nu, om);

        err   = max(abs(f1 - f2));
        worst = max(worst, err);
    end
end

fprintf('test_rhs_equivalence: worst |O(N) - O(N^2)| = %.3e ... ', worst);
assert(worst < tolerance, 'RHS implementations disagree (%.3e).', worst);
fprintf('PASS\n');
end
