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
%     1. Unsteady, Smax ~ 1 with Smin oscillating, and no swarmalator
%        completes a rotation (fx, fth ~ 0)          -> 'breathing polarized'
%     2. Unsteady otherwise -> split by the rotation indicators of Fig. 6,
%        evaluated separately for conformists and contrarians.  A group
%        "moves" in x (theta) if more than tol.lock of its members complete
%        a rotation in x (theta) over the analysed window:
%              every group moves in x and theta       'active bands'
%              every group moves in at least one,
%              some group is locked in the other      'swirling'
%              otherwise                              'unsteady (unclassified)'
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
%   WHY THE ROTATION TEST IS PER GROUP
%   An earlier version required the POOLED fractions fx, fth to exceed
%   1 - tol.rot.  That is fragile in the active-bands state: at the Fig. 5(c)
%   parameters (p, Kp, Kn) = (0.5, 2, -0.1) the contrarians drift through
%   theta slowly, so with T = 1000 only about half of them complete a full
%   theta rotation in the window (pooled fth ~ 0.7) and the run was labelled
%   'swirling'; with T = 3000 the same run reads as active bands.  What
%   actually separates the two states is whether a whole group is LOCKED in
%   one coordinate (in swirling the conformists never rotate in x, fx = 0
%   for that group), and that test does not depend on the window length.
%   The pooled fx, fth are still returned in diag for Fig. 6-style plots.
%
%   INPUTS
%     out - struct returned by SIMULATE
%     tol - struct of thresholds, all optional:
%           .sd     [0.02] tail std of Smax above which a run counts as unsteady
%           .V      [0.03] mean velocity above which a run counts as unsteady
%           .breath [0.01] tail peak-to-peak of Smin identifying breathing
%           .S      [0.05] tolerance on Smax/Smin being 0 or 1
%           .rot    [0.05] tolerance on the pooled rotation fractions being
%                          0 (used for the breathing polarized test)
%           .lock   [0.05] a group whose rotation fraction in a coordinate is
%                          at most this is "locked" in that coordinate
%           .tail   [0.30] tail fraction used for the time statistics
%           .burn   [0.30] burn-in fraction used for the rotation counts
%
%   OUTPUTS
%     name - char string, one of the labels above
%     diag - struct of diagnostics: .Smax .Smin .sdMax .ptpMin .V .fx .fth,
%            plus per-group fractions .fxGroup .fthGroup (conformists first,
%            empty groups omitted)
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
lockTol   = getdef(tol, 'lock',   0.05);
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
[fx, fth, dx, dth] = rotation_fractions(out.xu, out.thetau, burnFr);

% per-group rotation fractions (conformists, contrarians)
groups   = {out.isConformist(:), ~out.isConformist(:)};
groups   = groups(cellfun(@any, groups));
fxGroup  = cellfun(@(g) mean(dx(g)),  groups);
fthGroup = cellfun(@(g) mean(dth(g)), groups);

diag = struct('Smax', sMax, 'Smin', sMin, 'sdMax', sdMax, ...
              'ptpMin', ptpMin, 'V', V, 'fx', fx, 'fth', fth, ...
              'fxGroup', fxGroup, 'fthGroup', fthGroup);

isUnsteady = (sdMax > sdTol) || (V > vTol);

if isUnsteady
    % --- unsteady ---------------------------------------------------------
    if sMax > 1 - tolS && sMin > tolS && sMin < 1 - tolS && ptpMin > breathTol ...
            && fx < tolR && fth < tolR
        % the clumps survive (Smax still ~ 1), Smin oscillates and nobody
        % rotates: the polarized state orbiting its centre
        name = 'breathing polarized';
    else
        movesX = fxGroup  > lockTol;
        movesT = fthGroup > lockTol;
        if all(movesX & movesT)
            name = 'active bands';
        elseif all(movesX | movesT)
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
