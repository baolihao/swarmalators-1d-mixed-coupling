# Attractive and repulsive interactions in the one-dimensional swarmalator model

<p align="center">
  <img src="assets/banner.gif" width="900"
       alt="Breathing polarized, swirling and active-band states of the 1D swarmalator model, animated in the (x, theta) plane with S_max and S_min below">
</p>

<p align="center">
  <a href="https://doi.org/10.1103/PhysRevE.108.064214">Paper</a> ·
  <a href="results/supplementary_movie.mov">Supplementary movie</a> ·
  <a href="#citing">Citation</a>
</p>

The three unsteady states of Fig. 5: conformists (`K = Kp > 0`) in blue, contrarians
(`K = Kn < 0`) in red. The breathing panel spans six breathing periods, the other two
300 time units. Regenerate with `python examples/make_readme_assets.py`.

MATLAB code accompanying:

> B. Hao, M. Zhong and K. P. O'Keeffe,
> "Attractive and repulsive interactions in the one-dimensional swarmalator model",
> *Phys. Rev. E* **108**, 064214 (2023).
> [doi:10.1103/PhysRevE.108.064214](https://doi.org/10.1103/PhysRevE.108.064214)

## The model

`N` swarmalators on a ring, with position `xᵢ ∈ S¹` and phase `θᵢ ∈ S¹`:

```
ẋᵢ = ν + (Jᵢ/N) Σⱼ sin(xⱼ − xᵢ) cos(θⱼ − θᵢ)        (1)
θ̇ᵢ = ω + (Kᵢ/N) Σⱼ sin(θⱼ − θᵢ) cos(xⱼ − xᵢ)        (2)

h(K) = p·δ(K − Kp) + q·δ(K − Kn),  q = 1 − p,  Kp > 0 > Kn      (3)
```

A fraction `p` of **conformists** (`Kp > 0`) coexists with `q` **contrarians**
(`Kn < 0`). With `J = 1`, `ν = ω = 0`, three parameters remain: `(p, Kp, Kn)`.
Diagnostics are the rainbow order parameters `W± = (1/N) Σⱼ exp(i(xⱼ ± θⱼ))`, with
`Smax/Smin = max/min(|W₊|, |W₋|)`, and the mean speed `V = (1/N) Σⱼ ⟨|ẋⱼ|⟩ₜ`.

| State | `Smax` | `Smin` | `V` | rotations |
|---|---|---|---|---|
| static sync | 1 | 1 | 0 | 0, 0 |
| polarized | 1 | \|2p−1\| | 0 | 0, 0 |
| static phase wave | 1 | 0 | 0 | 0, 0 |
| static async | 0 | 0 | 0 | 0, 0 |
| breathing polarized | ≈1 | oscillates | >0 | 0, 0 |
| swirling | noisy | noisy | >0 | one = 1 |
| active bands | noisy | noisy | >0 | 1, 1 |

The four static states (Fig. 1 parameters): on top the swarmalators on the ring,
coloured by phase on a cyclic colour map; below the same snapshot in the `(x, θ)` plane.

<p align="center">
  <img src="assets/stationary_states.png" width="900"
       alt="Static sync, polarized, static phase wave and static async states on the ring and in the (x, theta) plane">
</p>

## Quick start

Requires **MATLAB R2020b+**. No toolboxes needed. (The Parallel Computing Toolbox is
used opportunistically by `fig04`; without it `parfor` becomes an ordinary loop.)

```matlab
>> startup_paths                       % run this first, once per session

>> out = simulate('p', 0.8, 'Kp', 0.5, 'Kn', -0.5, 'T', 1000);
>> [Smax, Smin] = order_parameters(out.x, out.theta);
>> classify_state(out)
ans =
    'polarized'

>> plot_ring(out.x, out.theta)                          % Fig. 1 style
>> plot_x_theta(out.x, out.theta, out.isConformist)     % Fig. 2 style
```

```matlab
>> addpath tests; run_all_tests   % correctness checks, ~1 min
>> run_everything                 % tests + all 7 figures, coarse, ~10-20 min
>> run_everything('full')         % paper resolution, hours
```

Every function has full help text (`help simulate`, `help classify_state`, …); the
non-obvious design decisions are documented there rather than here.

## Layout

```
startup_paths.m   adds src/, theory/, plotting/, figures/ to the path
src/              model, integration, diagnostics
theory/           linear stability, Sec. IV (Eqs. 27-31, 34-40, 41-42)
figures/          one script per paper figure
plotting/         plot_ring, plot_x_theta, animate_x_theta
tests/            run_all_tests
examples/         make_readme_assets.py (Python port; regenerates assets/)
assets/           README banner and static-state gallery
results/          published .eps figures + supplementary movie
```

| Paper figure | Script |
|---|---|
| Fig. 1 four static states on the ring | `fig01_stationary_states` |
| Fig. 2 the same four in `(x, θ)` | `fig02_x_theta_plane` |
| Fig. 3 `Smax, Smin, V` vs `p` | `fig03_order_parameters_vs_p` |
| Fig. 4 `(p, Kn)` phase diagram | `fig04_phase_diagram` |
| Fig. 5 the three unsteady states | `fig05_unsteady_states` |
| Fig. 6 rotation fractions vs `p` | `fig06_rotation_fractions` |
| Fig. 7 Gaussian / mixed-Gaussian `h(K)` | `fig07_gaussian_couplings` |

`results/` holds the published `.eps` figures under the same numbering, so
`results/fig05c_active_bands.eps` is the panel that `figures/fig05_unsteady_states.m`
regenerates.

## Notes

Three places where output can legitimately differ from the published figures:

- **Fig. 4** needs `N = 5000` and `T ≥ 800`. Eq. (42) is a continuum result, so at small
  `N` the static async region comes out too small; short runs leave transients that make
  the diagram speckled.
- **Fig. 5(a)** the breathing amplitude is set by the initial condition, not by the
  parameters — from random data it depends on the seed. `polarized_ic` makes it
  deterministic.
- **Fig. 6** which of `δx`, `δθ` saturates first is a convention; ours is the mirror of
  the published panel. The region structure is the same.
- **Unsteady labels.** `classify_state` separates swirling from active bands by asking,
  for conformists and contrarians separately, whether the group is locked in `x` or `θ`
  (no member completes a rotation). The pooled fractions in the table above are window
  dependent: at the Fig. 5(c) parameters the contrarians drift slowly in `θ`, so with
  `T = 1000` only about half of them complete a rotation even though the state is
  active bands.

## Citing

```bibtex
@article{Hao2023Swarmalator1D,
  title   = {Attractive and repulsive interactions in the one-dimensional swarmalator model},
  author  = {Hao, Baoli and Zhong, Ming and O'Keeffe, Kevin},
  journal = {Physical Review E},
  volume  = {108},
  number  = {6},
  pages   = {064214},
  year    = {2023},
  doi     = {10.1103/PhysRevE.108.064214}
}
```

## Related work

This paper is the mixed-sign `Kᵢ` entry in a series on the 1D swarmalator model:

1. K. P. O'Keeffe, S. Ceron and K. Petersen,
   "Collective behavior of swarmalators on a ring",
   *Phys. Rev. E* **105**, 014211 (2022).
   [doi:10.1103/PhysRevE.105.014211](https://doi.org/10.1103/PhysRevE.105.014211)
   — uniform `(J, K)`.
2. S. Yoon, K. P. O'Keeffe, J. F. F. Mendes and A. V. Goltsev,
   "Sync and swarm: solvable model of nonidentical swarmalators",
   *Phys. Rev. Lett.* **129**, 208002 (2022).
   [doi:10.1103/PhysRevLett.129.208002](https://doi.org/10.1103/PhysRevLett.129.208002)
   — distributed natural frequencies.
3. K. P. O'Keeffe and H. Hong,
   "Swarmalators on a ring with distributed couplings",
   *Phys. Rev. E* **105**, 064208 (2022).
   [doi:10.1103/PhysRevE.105.064208](https://doi.org/10.1103/PhysRevE.105.064208)
   — random `Kⱼ` of a single sign.

More swarmalator code: [github.com/Khev/swarmalators](https://github.com/Khev/swarmalators).

Supported by NSF-2225507 (M.Z.). MIT licensed — see [LICENSE](LICENSE).
