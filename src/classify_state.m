function [name, diag] = classify_state(out, tol)
%CLASSIFY_STATE Label a simulation as one of the seven collective states.
%
%   [name, diag] = CLASSIFY_STATE(out, tol)
%
%   Applies the decision rules of Sec. III of Hao, Zhong & O'Keeffe, Phys.
%   Rev. E 108, 064214 (2023) to the output of SIMULATE.
%
%   DECISION TREE
%     A run counts as UNSTEADY if EITHER
%         std(Smax) over the tail > tol.sd     (the order parameters wobble)
%       OR
%         V > tol.V                            (the swarmalators keep moving)
%
%     1. Unsteady, and Smax ~ 1 with Smin oscillating -> 'breathing polarized'
%     2. Unsteady otherwise -> split by the rotation fractions of Fig. 6:
%              both ~ 1        'active bands'
%              exactly one ~ 1 'swirling'
%              otherwise       'unsteady (unclassified)'
%     3. Static -> split by (Smax, Smin):
%              Smax ~ 0             'static async'
%              Smax ~ 1, Smin ~ 1   'static sync'
%              Smax ~ 1, Smin ~ 0   'static phase wave'
%              Smax ~ 1, 0<Smin<1   'polarized'   (Smin -> |2p-1|)
%
%   WHY BOTH CRITERIA ARE NEEDED
%   Neither diagnostic works alone, and getting this wrong is the single
%   easiest way to produce a garbled phase diagram:
%
%   * V alone fails on the polarized state.  The eigenvalue
%     lambda_1 = ±(1/2) sqrt(J (q Kp + p Kn)) of Eq. (24) is purely imaginary
%     wherever the state is stable, so the polarized state is a CENTRE at
%     linear order: it keeps a small undamped oscillation whose amplitude is
%     set by the initial condition and never decays.  So V ~ 5e-3 ... 2e-2 even
%     for a genuinely "static" polarized run, which is far above the ~1e-7 of
%     the sync, phase-wave and async states.
%
%   * std(Smax) alone fails below Kn = -J.  There the conformists lock into a
%     rigid clump while the contrarians stay spread out.  The MAGNITUDES |W±|
%     are then constant in time (std ~ 1e-4, looks perfectly static) even
%     though V ~ 1e-1 and the swarmalators are plainly moving.  Classifying on
%     std alone labels this whole region 'breathing polarized', which is what
%     it looked like before this was fixed.
%
%   Taking the union of the two tests catches both families.  The default
%   tol.V = 0.03 sits comfortably between the polarized centre oscillation
%   (<= 2e-2) and the genuinely unsteady states (>= 5e-2).
%
%   INPUTS
%     out - struct returned by SIMULATE
%     tol - struct of thresholds, all optional:
%           .sd     [0.02] tail std of Smax above which a run counts as unsteady
%           .V      [0.03] mean velocity above which a run counts as unsteady
%           .breath [0.01] tail peak-to-peak of Smin identifying breathing
%           .S      [0.05] tolerance on Smax/Smin being 0 or 1
%           .rot    [0.05] tolerance on the rotation fractions being 1
%           .tail   [0.30] tail fraction used for the time statistics
%           .burn   [0.30] burn-in fraction used for the rotation counts
%
%   OUTPUTS
%     name - char string, one of the labels above
%     diag - struct of diagnostics: .Smax .Smin .sdMax .ptpMin .V .fx .fth
%
%   CAVEAT
%   This classifier is a convenience heuristic calibrated on the parameter
%   sets used in the paper's figures.  Near a bifurcation, or for short runs,
%   inspect the diagnostics (and the figures) rather than trusting the label.
%
%   See also SIMULATE, ORDER_PARAMETERS, MEAN_VELOCITY, ROTATION_FRACTIONS.

if nargin < 2, tol = struct(); end
sdTol     = getdef(tol, 'sd',     0.02);
vTol      = getdef(tol, 'V',      0.03);
breathTol = getdef(tol, 'breath', 0.01);
tolS      = getdef(tol, 'S',      0.05);
tolR      = getdef(tol, 'rot',    0.05);
tailFr    = getdef(tol, 'tail',   0.30);
burnFr    = getdef(tol, 'burn',   0.30);

[Smax, Smin] = order_parameters(out.x, out.theta);
nt = numel(Smax);
k0 = max(1, nt - floor(tailFr * nt) + 1);

tMax = Smax(k0:end);
tMin = Smin(k0:end);

sMax   = mean(tMax);
sMin   = mean(tMin);
sdMax  = std(tMax);
ptpMin = max(tMin) - min(tMin);

V         = mean_velocity(out.x, out.theta, out.J, tailFr);
[fx, fth] = rotation_fractions(out.xu, out.thetau, burnFr);

diag = struct('Smax', sMax, 'Smin', sMin, 'sdMax', sdMax, ...
              'ptpMin', ptpMin, 'V', V, 'fx', fx, 'fth', fth);

isUnsteady = (sdMax > sdTol) || (V > vTol);

if isUnsteady
    % --- unsteady ---------------------------------------------------------
    if sMax > 1 - tolS && sMin > tolS && sMin < 1 - tolS && ptpMin > breathTol
        % the clumps survive (Smax still ~ 1) but Smin oscillates: the
        % polarized state orbiting its centre
        name = 'breathing polarized';
    else
        rx = fx  > 1 - tolR;
        rt = fth > 1 - tolR;
        if rx && rt
            name = 'active bands';
        elseif rx || rt
            name = 'swirling';
        else
            name = 'unsteady (unclassified)';
        end
    end

else
    % --- static -----------------------------------------------------------
    if sMax < tolS
        name = 'static async';
    elseif sMin > 1 - tolS
        name = 'static sync';
    elseif sMin < tolS
        name = 'static phase wave';
    else
        name = 'polarized';
    end
end
end

% -------------------------------------------------------------------------
function v = getdef(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
