function test_unsteady_states()
%TEST_UNSTEADY_STATES Regression test: the three Fig. 5 states are labelled right.
%
%   Runs the three parameter sets of Fig. 5 exactly as FIG05_UNSTEADY_STATES
%   does (N = 500, T = 1000, dt = 0.25, seed 1; panel (a) from the perturbed
%   polarized fixed point) and checks that CLASSIFY_STATE returns the state
%   named in the figure caption.  Panel (c) is the case that the pooled
%   rotation-fraction rule used to get wrong (see CLASSIFY_STATE).
%
%   Usage:  startup_paths; test_unsteady_states
%
%   Runtime: well under a minute.

N = 500; T = 1000; dt = 0.25;

cases = { ...
  % name                   p     Kp    Kn    eps   expected
  {'(a) breathing',        0.75, 0.1, -0.7,  0.5, 'breathing polarized'}, ...
  {'(b) swirling',         0.60, 1.0, -0.5,  0,   'swirling'}, ...
  {'(c) active bands',     0.50, 2.0, -0.1,  0,   'active bands'}};

nFail = 0;
for c = 1:numel(cases)
    [name, p, Kp, Kn, eps, expected] = cases{c}{:};
    args = {'N', N, 'T', T, 'dt', dt, 'J', 1, 'p', p, 'Kp', Kp, 'Kn', Kn, 'seed', 1};
    if eps > 0
        [x0, th0] = polarized_ic(N, p, eps, 0);
        args = [args, {'x0', x0, 'theta0', th0}]; %#ok<AGROW>
    end
    out = simulate(args{:});
    [label, d] = classify_state(out);
    ok = strcmp(label, expected);
    fprintf('%-18s got %-22s expect %-22s [%s]  fx=%.2f fth=%.2f  groups fx=[%s] fth=[%s]\n', ...
            name, label, expected, tern(ok, 'PASS', 'FAIL'), d.fx, d.fth, ...
            num2str(d.fxGroup, '%.2f '), num2str(d.fthGroup, '%.2f '));
    nFail = nFail + ~ok;
end
assert(nFail == 0, '%d of the Fig. 5 states were mislabelled.', nFail);
end

% -------------------------------------------------------------------------
function s = tern(c, a, b)
if c, s = a; else, s = b; end
end
