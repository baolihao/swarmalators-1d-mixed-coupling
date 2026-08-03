function [K, isConformist] = sample_couplings(N, dist, opts)
%SAMPLE_COUPLINGS Draw the phase couplings K_i from a given distribution.
%
%   [K, isConformist] = SAMPLE_COUPLINGS(N, dist, opts)
%
%   INPUTS
%     N     - number of swarmalators
%     dist  - one of
%             'double_delta'    h(K) = p delta(K - Kp) + q delta(K - Kn)   [Eq. (3)]
%             'gaussian'        h(K) ~ Normal(mu, sigma)                   [Sec. V.1]
%             'mixed_gaussian'  h(K) ~ p N(Kp,sigma) + (1-p) N(Kn,sigma)   [Sec. V.2]
%     opts  - struct of parameters; fields used depend on dist:
%             .p     fraction of conformists          (double_delta, mixed_gaussian)
%             .Kp    conformist coupling, Kp > 0      (double_delta, mixed_gaussian)
%             .Kn    contrarian coupling, Kn < 0      (double_delta, mixed_gaussian)
%             .mu    mean                             (gaussian)
%             .sigma standard deviation               (gaussian, mixed_gaussian)
%
%   OUTPUTS
%     K            - N-by-1 vector of phase couplings
%     isConformist - N-by-1 logical, true for the n_p swarmalators assigned Kp
%                    (for 'gaussian' this is simply K > 0)
%
%   The conformist/contrarian split is DETERMINISTIC: the first
%   n_p = floor(p*N) indices are conformists.  Because the initial conditions
%   are drawn i.i.d. uniformly this is statistically equivalent to a random
%   assignment but removes one source of run-to-run variability, and it makes
%   n_p exactly reproducible (the paper's stability analysis in Sec. IV uses
%   n_p as an integer count).
%
%   Reference: Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023).

if nargin < 3, opts = struct(); end

isConformist = false(N, 1);

switch lower(dist)

    case 'double_delta'
        p  = getfield_default(opts, 'p',  0.5);
        Kp = getfield_default(opts, 'Kp', 0.5);
        Kn = getfield_default(opts, 'Kn', -0.5);

        n_p                 = floor(p * N);
        isConformist(1:n_p) = true;

        K            = zeros(N, 1);
        K( isConformist) = Kp;
        K(~isConformist) = Kn;

    case 'gaussian'
        mu    = getfield_default(opts, 'mu',    -0.5);
        sigma = getfield_default(opts, 'sigma',  0.5);

        K            = mu + sigma * randn(N, 1);
        isConformist = K > 0;

    case 'mixed_gaussian'
        p     = getfield_default(opts, 'p',     0.5);
        Kp    = getfield_default(opts, 'Kp',    1.0);
        Kn    = getfield_default(opts, 'Kn',   -2.0);
        sigma = getfield_default(opts, 'sigma', 0.5);

        n_p                 = floor(p * N);
        isConformist(1:n_p) = true;

        K                = zeros(N, 1);
        K( isConformist) = Kp + sigma * randn(n_p, 1);
        K(~isConformist) = Kn + sigma * randn(N - n_p, 1);

    otherwise
        error('sample_couplings:unknownDist', ...
              'Unknown distribution ''%s''. Use double_delta | gaussian | mixed_gaussian.', dist);
end
end

% -------------------------------------------------------------------------
function v = getfield_default(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end
