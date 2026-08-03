function out = simulate(varargin)
%SIMULATE Integrate the 1D swarmalator model and return the trajectory.
%
%   out = SIMULATE('Name', Value, ...)
%
%   NAME-VALUE OPTIONS (defaults in brackets)
%     'N'        [500]            number of swarmalators
%     'T'        [1000]           final time
%     'dt'       [0.1]            output sampling interval (NOT the solver
%                                 step: ode45 is adaptive; dt only sets the
%                                 grid on which the dense output is sampled)
%     'p'        [0.5]            fraction of conformists
%     'Kp'       [0.5]            conformist phase coupling  (Kp > 0)
%     'Kn'       [-0.5]           contrarian phase coupling  (Kn < 0)
%     'J'        [1]              spatial coupling (scalar or N-by-1)
%     'nu'       [0]              natural spatial frequency
%     'omega'    [0]              natural phase frequency
%     'dist'     ['double_delta'] coupling distribution, see SAMPLE_COUPLINGS
%     'sigma'    [0.5]            std dev for the gaussian variants
%     'mu'       [-0.5]           mean for dist = 'gaussian'
%     'seed'     [[]]             rng seed; [] leaves the rng untouched
%     'x0'       [[]]             N-by-1 initial positions; [] = U(0,2pi)
%     'theta0'   [[]]             N-by-1 initial phases;    [] = U(0,2pi)
%     'RelTol'   [1e-6]           ode45 relative tolerance
%     'AbsTol'   [1e-8]           ode45 absolute tolerance
%     'Pairwise' [false]          use the O(N^2) RHS instead of the O(N) one
%
%   OUTPUT STRUCT out
%     .t            1-by-nt sample times
%     .x            N-by-nt positions, wrapped to [0, 2pi)
%     .theta        N-by-nt phases,    wrapped to [0, 2pi)
%     .xu, .thetau  N-by-nt unwrapped-in-time trajectories (for rotation counts)
%     .K            N-by-1 phase couplings actually used
%     .J            N-by-1 spatial couplings actually used
%     .isConformist N-by-1 logical mask
%     .params       struct of every resolved option
%
%   EXAMPLE
%     out = simulate('p', 0.8, 'Kp', 0.5, 'Kn', -0.5, 'T', 1000);
%     [Smax, Smin] = order_parameters(out.x, out.theta);
%
%   Reference: Hao, Zhong & O'Keeffe, "Attractive and repulsive interactions
%   in the one-dimensional swarmalator model", Phys. Rev. E 108, 064214 (2023).
%
%   See also SWARMALATOR_RHS, SAMPLE_COUPLINGS, ORDER_PARAMETERS.

ip = inputParser;
ip.FunctionName = 'simulate';
addParameter(ip, 'N',        500);
addParameter(ip, 'T',        1000);
addParameter(ip, 'dt',       0.1);
addParameter(ip, 'p',        0.5);
addParameter(ip, 'Kp',       0.5);
addParameter(ip, 'Kn',      -0.5);
addParameter(ip, 'J',        1);
addParameter(ip, 'nu',       0);
addParameter(ip, 'omega',    0);
addParameter(ip, 'dist',     'double_delta');
addParameter(ip, 'sigma',    0.5);
addParameter(ip, 'mu',      -0.5);
addParameter(ip, 'seed',     []);
addParameter(ip, 'x0',       []);
addParameter(ip, 'theta0',   []);
addParameter(ip, 'RelTol',   1e-6);
addParameter(ip, 'AbsTol',   1e-8);
addParameter(ip, 'Pairwise', false);
parse(ip, varargin{:});
P = ip.Results;

if ~isempty(P.seed)
    rng(P.seed);
end

N = P.N;

% ---- couplings ---------------------------------------------------------
copts = struct('p', P.p, 'Kp', P.Kp, 'Kn', P.Kn, 'sigma', P.sigma, 'mu', P.mu);
[K, isConformist] = sample_couplings(N, P.dist, copts);

J = P.J;
if isscalar(J), J = J * ones(N, 1); end

% ---- initial conditions ------------------------------------------------
x0     = P.x0;
theta0 = P.theta0;
if isempty(x0),     x0     = 2*pi * rand(N, 1); end
if isempty(theta0), theta0 = 2*pi * rand(N, 1); end
y0 = [x0(:); theta0(:)];

% ---- integrate ---------------------------------------------------------
if P.Pairwise
    rhs = @(t, y) swarmalator_rhs_pairwise(t, y, J, K, P.nu, P.omega);
else
    rhs = @(t, y) swarmalator_rhs(t, y, J, K, P.nu, P.omega);
end

odeopts = odeset('RelTol', P.RelTol, 'AbsTol', P.AbsTol);
sol     = ode45(rhs, [0, P.T], y0, odeopts);

t    = 0 : P.dt : P.T;
yint = deval(sol, t);

xu     = yint(1:N,     :);
thetau = yint(N+1:2*N, :);

% ---- pack --------------------------------------------------------------
out = struct();
out.t            = t;
out.xu           = xu;
out.thetau       = thetau;
out.x            = mod(xu,     2*pi);
out.theta        = mod(thetau, 2*pi);
out.K            = K;
out.J            = J;
out.isConformist = isConformist;
out.params       = P;
end
