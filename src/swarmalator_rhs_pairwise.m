function dydt = swarmalator_rhs_pairwise(~, y, J, K, nu, omega)
%SWARMALATOR_RHS_PAIRWISE Naive O(N^2) right-hand side of the 1D model.
%
%   Direct transcription of Eqs. (1)-(2) of Hao, Zhong & O'Keeffe, Phys. Rev.
%   E 108, 064214 (2023).  Kept as a readable reference implementation and as
%   the ground truth for tests/test_rhs_equivalence.m.
%
%   Use SWARMALATOR_RHS for production runs: it is mathematically identical
%   but costs O(N) per evaluation instead of O(N^2).
%
%   See also SWARMALATOR_RHS.

N     = numel(y) / 2;
x     = y(1:N);          % column
theta = y(N+1:2*N);      % column

dx    = x.'     - x;     % dx(i,j)  = x_j - x_i
dth   = theta.' - theta; % dth(i,j) = th_j - th_i

xdot     = nu    + (J / N) .* sum(sin(dx)  .* cos(dth), 2);
thetadot = omega + (K / N) .* sum(sin(dth) .* cos(dx),  2);

dydt = [xdot; thetadot];
end
