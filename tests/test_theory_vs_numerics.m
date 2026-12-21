function test_theory_vs_numerics()
%TEST_THEORY_VS_NUMERICS Check the Sec. IV boundaries against simulation.
%
%   Integrates a handful of parameter sets that sit clearly on one side or the
%   other of an analytical boundary and checks that CLASSIFY_STATE returns the
%   predicted state.  Points are chosen well away from the boundaries so the
%   test is not flaky; it is a sanity check on the theory module, not a
%   precision measurement of the transition locations.
%
%   Boundaries exercised:
%     POLARIZED_STABILITY   Eqs. (27)-(29)
%     ASYNC_CRITICAL_P      Eq.  (42)
%     SYNC_STABILITY        Eqs. (39)-(40)
%
%   Usage:  startup_paths; test_theory_vs_numerics
%
%   Runtime: ~1 minute.

N = 400; T = 1500; dt = 0.5; J = 1; seed = 5;

cases = { ...
  % p     Kp     Kn      expected label          why
  {1.00,  0.5,  -0.5,   'static sync',        'Eqs. 39-40: p=1 so all K>0'}, ...
  {0.80,  0.5,  -0.5,   'polarized',          'Eqs. 27-29 all satisfied'}, ...
  {0.90,  0.5,  -0.25,  'polarized',          'p > Kp/(Kp-Kn) = 0.667'}, ...
  {0.20,  0.5,  -0.5,   'static phase wave',  'p < 1/2, Eq. 29 violated'}, ...
  {0.10,  0.5,  -3.0,   'static async',       'p < p_s = 0.571, Eq. 42'}, ...
};

nFail = 0;
for c = 1:numel(cases)
    [p, Kp, Kn, expected, why] = cases{c}{:};

    out        = simulate('N', N, 'T', T, 'dt', dt, 'J', J, ...
                          'p', p, 'Kp', Kp, 'Kn', Kn, 'seed', seed);
    [label, d] = classify_state(out);

    ok = strcmp(label, expected);
    fprintf('(p,Kp,Kn)=(%.2f,%.1f,%.2f)  got %-20s expect %-20s [%s] %s\n', ...
            p, Kp, Kn, label, expected, why, tern(ok, 'PASS', 'FAIL'));
    if ~ok
        nFail = nFail + 1;
        fprintf('    diagnostics: Smax=%.3f Smin=%.3f sdMax=%.4f V=%.2e fx=%.2f fth=%.2f\n', ...
                d.Smax, d.Smin, d.sdMax, d.V, d.fx, d.fth);
    end
end

% --- consistency of the theory helpers themselves ------------------------
assert( polarized_stability(1, 0.5, -0.5,  0.8), 'polarized_stability false negative');
assert(~polarized_stability(1, 0.5, -0.5,  0.3), 'polarized_stability false positive (p<1/2)');
assert(~polarized_stability(1, 0.5, -2.0,  0.8), 'polarized_stability false positive (Hopf)');
assert( sync_stability(1, 0.5, -0.5, 1.0, 100),  'sync_stability false negative (p = 1, Kn irrelevant)');
assert(~sync_stability(1, 0.5, -0.5, 0.8, 100),  'sync_stability false positive (contrarians present)');
% p_s = -(J + Kn)/(Kp - Kn) = -(1 - 3)/(0.5 + 3) = 2/3.5 = 4/7
assert(abs(async_critical_p(1, 0.5, -3) - 4/7) < 1e-12, 'async_critical_p wrong');
fprintf('theory helper assertions ... PASS\n');

assert(nFail == 0, '%d numerical case(s) did not match the predicted state.', nFail);
end

% -------------------------------------------------------------------------
function s = tern(c, a, b)
if c, s = a; else, s = b; end
end
