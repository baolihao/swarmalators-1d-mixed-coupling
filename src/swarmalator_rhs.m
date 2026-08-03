function dydt = swarmalator_rhs(~, y, J, K, nu, omega)
%SWARMALATOR_RHS Right-hand side of the 1D swarmalator model (O(N) form).
%
%   dydt = SWARMALATOR_RHS(t, y, J, K, nu, omega) evaluates
%
%       xdot_i     = nu    + (J_i/N) * sum_j sin(x_j - x_i) cos(th_j - th_i)
%       thetadot_i = omega + (K_i/N) * sum_j sin(th_j - th_i) cos(x_j - x_i)
%
%   which are Eqs. (1)-(2) of Hao, Zhong & O'Keeffe, Phys. Rev. E 108,
%   064214 (2023).
%
%   INPUTS
%     t      - time (unused; present for ode45 compatibility)
%     y      - 2N-by-1 state vector [x; theta]
%     J      - N-by-1 (or scalar) spatial coupling constants J_i
%     K      - N-by-1 (or scalar) phase coupling constants K_i
%     nu     - scalar natural spatial frequency
%     omega  - scalar natural phase frequency
%
%   OUTPUT
%     dydt   - 2N-by-1 derivative [xdot; thetadot]
%
%   IMPLEMENTATION NOTE
%   The double sums are evaluated in O(N) rather than O(N^2) using the exact
%   identities
%
%       sin(x_j-x_i) cos(th_j-th_i) = 1/2 [ sin(xi_j-xi_i) + sin(eta_j-eta_i) ]
%       sin(th_j-th_i) cos(x_j-x_i) = 1/2 [ sin(xi_j-xi_i) - sin(eta_j-eta_i) ]
%
%   with xi = x + theta, eta = x - theta.  Summing over j and introducing the
%   rainbow order parameters W± = (1/N) sum_j exp(i (x_j ± theta_j)) gives
%
%       xdot_i     = nu    + (J_i/2) [ Im(W+ e^{-i xi_i}) + Im(W- e^{-i eta_i}) ]
%       thetadot_i = omega + (K_i/2) [ Im(W+ e^{-i xi_i}) - Im(W- e^{-i eta_i}) ]
%
%   which is exactly Eqs. (5)-(6) of the paper.  This is mathematically
%   identical to the naive pairwise sum (verified to machine precision by
%   tests/test_rhs_equivalence.m) but makes N = 5000 phase diagrams tractable.
%
%   See also SWARMALATOR_RHS_PAIRWISE, SIMULATE.

N     = numel(y) / 2;
x     = y(1:N);
theta = y(N+1:2*N);

xi  = x + theta;
eta = x - theta;

% Rainbow order parameters W± (scalars)
Wp = mean(exp(1i * xi));
Wm = mean(exp(1i * eta));

% a_i = Im(W+ e^{-i xi_i}) = mean_j sin(xi_j - xi_i)
a = imag(Wp * exp(-1i * xi));
b = imag(Wm * exp(-1i * eta));

xdot     = nu    + (J / 2) .* (a + b);
thetadot = omega + (K / 2) .* (a - b);

dydt = [xdot; thetadot];
end
