function [x0, theta0] = polarized_ic(N, p, eps, seed, mode)
%POLARIZED_IC Exact polarized fixed point, optionally perturbed.
%
%   [x0, theta0] = POLARIZED_IC(N, p, eps, seed, mode)
%
%   Builds the polarized fixed point of Sec. III.B / IV.A of Hao, Zhong &
%   O'Keeffe, Phys. Rev. E 108, 064214 (2023).  The four fixed points are
%
%       (x*, th*), (x*+pi/2, th*+pi/2), (x*+pi, th*+pi), (x*+3pi/2, th*+3pi/2)
%
%   ordered Conformist -> Contrarian -> Conformist -> Contrarian.  Taking
%   x* = th* = 0, the n_p = floor(pN) conformists are split evenly between
%   (0,0) and (pi,pi) and the n_q contrarians between (pi/2,pi/2) and
%   (3pi/2,3pi/2).  This makes eta_i = x_i - th_i = 0 for every i (so S- = 1)
%   and xi_i = x_i + th_i in {0, pi}, giving S+ = |p - q| = |2p - 1|, the value
%   the polarized branch takes in Fig. 3.
%
%   WHY THIS EXISTS
%   The polarized state is a CENTRE at linear order: lambda_1 of Eq. (24) is
%   purely imaginary wherever the state is stable, so a perturbation neither
%   grows nor decays.  The breathing polarized state of Fig. 5(a) is therefore
%   this same fixed point orbiting at an amplitude set entirely by the initial
%   condition -- starting from uniform random initial data, whether you see
%   "polarized" or "breathing polarized" depends on the seed.  Passing an
%   explicit eps makes the breathing amplitude reproducible.
%
%   INPUTS
%     N    - number of swarmalators (the conformist ordering must match
%            SAMPLE_COUPLINGS, i.e. indices 1..floor(pN) are conformists)
%     p    - fraction of conformists
%     eps  - perturbation amplitude in radians (default 0, i.e. the exact
%            fixed point).  See the calibration table below.
%     seed - optional rng seed for the perturbation
%     mode - 'clump'    (default) displace each of the four CLUMPS rigidly by
%                       a random amount.  This is the perturbation that
%                       actually excites the breathing mode.
%            'particle' displace every swarmalator independently.  Because the
%                       dynamics couple only through the mean fields W±, this
%                       largely averages out and barely breathes -- provided
%                       for comparison.
%
%   CALIBRATION at the Fig. 5(a) parameters (p,Kp,Kn) = (0.75, 0.1, -0.7),
%   N = 500, T = 1000, mode 'clump', measured over the last 30% of the run:
%
%       eps    peak-to-peak Smin     V
%       0.0        0.0000         2.6e-08   (exact fixed point)
%       0.1        0.0025         1.6e-02
%       0.3        0.0226         4.8e-02
%       0.5        0.0619         7.8e-02   <- comparable to Fig. 5(a)/(d)
%       0.8        0.1446         1.2e-01
%
%   OUTPUTS
%     x0, theta0 - N-by-1 initial conditions, ready for SIMULATE
%
%   EXAMPLE (reproducible breathing polarized, Fig. 5(a) parameters)
%     [x0, th0] = polarized_ic(500, 0.75, 0.5, 0);
%     out = simulate('N',500,'p',0.75,'Kp',0.1,'Kn',-0.7, ...
%                    'T',1000,'dt',0.25,'x0',x0,'theta0',th0);
%
%   See also SIMULATE, SAMPLE_COUPLINGS, CLASSIFY_STATE.

if nargin < 3 || isempty(eps),  eps  = 0;       end
if nargin < 5 || isempty(mode), mode = 'clump'; end
if nargin >= 4 && ~isempty(seed), rng(seed); end

n_p = floor(p * N);
n_q = N - n_p;

x0 = zeros(N, 1);

% conformists: half at 0, half at pi
h1 = floor(n_p / 2);
x0(1:h1)      = 0;
x0(h1+1:n_p)  = pi;

% contrarians: half at pi/2, half at 3pi/2
h2 = floor(n_q / 2);
x0(n_p+1 : n_p+h2) = pi/2;
x0(n_p+h2+1 : N)   = 3*pi/2;

theta0 = x0;   % eta = x - theta = 0 at the fixed point

if eps > 0
    switch lower(mode)
        case 'clump'
            clumps = {1:h1, h1+1:n_p, n_p+1:n_p+h2, n_p+h2+1:N};
            for c = 1:numel(clumps)
                idx = clumps{c};
                if isempty(idx), continue; end
                x0(idx)     = x0(idx)     + eps * randn;
                theta0(idx) = theta0(idx) + eps * randn;
            end
        case 'particle'
            x0     = x0     + eps * randn(N, 1);
            theta0 = theta0 + eps * randn(N, 1);
        otherwise
            error('polarized_ic:mode', 'mode must be ''clump'' or ''particle''.');
    end
end
end
