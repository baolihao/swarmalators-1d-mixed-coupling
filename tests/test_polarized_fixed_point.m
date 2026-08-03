function test_polarized_fixed_point()
%TEST_POLARIZED_FIXED_POINT Check the analytic polarized state.
%
%   Three things are verified at the fixed point built by POLARIZED_IC:
%     1. it is a genuine equilibrium: max|dy/dt| = 0 to machine precision;
%     2. S- = 1 exactly (eta_i = x_i - theta_i is uniform);
%     3. S+ = |2p - 1|, the value the polarized branch takes in Fig. 3.
%
%   Usage:  startup_paths; test_polarized_fixed_point

N  = 500;
J  = 1;
Kp = 0.5;
Kn = -0.5;

for p = [0.6, 0.7, 0.75, 0.8, 0.9]
    [x0, th0] = polarized_ic(N, p, 0);

    [K, ~] = sample_couplings(N, 'double_delta', struct('p', p, 'Kp', Kp, 'Kn', Kn));
    Jv     = J * ones(N, 1);

    f    = swarmalator_rhs_pairwise(0, [x0; th0], Jv, K, 0, 0);
    resid = max(abs(f));

    [Smax, Smin] = order_parameters(x0, th0);

    % floor(pN)/N is the realised conformist fraction
    pr       = floor(p * N) / N;
    expected = abs(2 * pr - 1);

    fprintf(['test_polarized_fixed_point p=%.2f: |dy/dt|=%.2e, ' ...
             'Smax=%.6f, Smin=%.6f (expected %.6f) ... '], ...
            p, resid, Smax, Smin, expected);

    assert(resid < 1e-12,  'Not a fixed point (residual %.2e).', resid);
    assert(abs(Smax - 1) < 1e-12, 'S- should equal 1, got %.6f.', Smax);
    assert(abs(Smin - expected) < 1e-9, ...
           'S+ should equal |2p-1| = %.6f, got %.6f.', expected, Smin);
    fprintf('PASS\n');
end
end
