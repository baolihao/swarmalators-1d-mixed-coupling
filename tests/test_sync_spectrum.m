function test_sync_spectrum()
%TEST_SYNC_SPECTRUM Check SYNC_STABILITY against a numerical Jacobian.
%
%   Builds the finite-difference Jacobian of SWARMALATOR_RHS_PAIRWISE at the
%   static sync state for several (N, p, Kp, Kn), including the endpoints
%   p = 0 and p = 1, and compares its eigenvalues (with multiplicity) with
%   the spectrum returned by SYNC_STABILITY.  The couplings are assigned
%   exactly as SAMPLE_COUPLINGS does it, so n_p = floor(p N) in both.
%
%   Usage:  startup_paths; test_sync_spectrum

cases = [ ...   % N    p     Kp    Kn     J
           20   0.60  0.5  -0.5   1.0 ;
           21   0.50  0.5  -0.3   1.0 ;
           10   0.90  1.0  -2.0   1.0 ;
           12   1.00  0.5  -0.5   1.0 ;
           12   0.00  0.5  -0.7   1.0 ;
           15   0.40  0.8  -1.3   0.6 ];

h = 1e-6;
for c = 1:size(cases, 1)
    N = cases(c, 1); p = cases(c, 2); Kp = cases(c, 3); Kn = cases(c, 4); J = cases(c, 5);

    K = sample_couplings(N, 'double_delta', struct('p', p, 'Kp', Kp, 'Kn', Kn));
    y0 = [0.3 * ones(N, 1); 1.1 * ones(N, 1)];

    M = zeros(2 * N);
    for k = 1:2 * N
        e = zeros(2 * N, 1); e(k) = h;
        M(:, k) = (swarmalator_rhs_pairwise(0, y0 + e, J, K, 0, 0) - ...
                   swarmalator_rhs_pairwise(0, y0 - e, J, K, 0, 0)) / (2 * h);
    end
    ev_num = sort(real(eig(M)));

    [~, lam] = sync_stability(J, Kp, Kn, p, N);
    ev_th = sort(repelem(lam.values, lam.multiplicity));

    err = max(abs(ev_num - ev_th));
    fprintf('N=%2d p=%.2f Kp=%.1f Kn=%.1f J=%.1f   max|eig error| = %.1e\n', ...
            N, p, Kp, Kn, J, err);
    assert(numel(ev_th) == 2 * N, 'spectrum has the wrong size');
    assert(err < 1e-6, 'sync spectrum mismatch for case %d', c);
end

% stability verdicts, including the p = 1 endpoint where Kn is irrelevant
assert( sync_stability(1, 0.5, -0.5, 1.0, 100), 'p = 1 must be stable for any Kn');
assert(~sync_stability(1, 0.5, -0.5, 0.9, 100), 'n_n >= 2 contrarians must destabilize');
assert( sync_stability(1, 5.0, -0.1, 0.99, 20), 'single contrarian with Kp + (N-1)Kn > 0');
assert(~sync_stability(1, 0.5, -0.5, 0.96, 20), 'single contrarian with Kp + (N-1)Kn < 0');
assert(~sync_stability(-1, 0.5, 0.5, 1.0, 100), 'J < 0 must destabilize');
fprintf('sync spectrum and stability verdicts ... PASS\n');
end
