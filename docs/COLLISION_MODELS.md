# Collision models

ICARION describes ion–neutral interactions through mobility-based friction,
a local Ornstein–Uhlenbeck (OU) velocity update, or stochastic binary scattering.
This document gives the mathematical conventions. The
[user guide](../rtd/collision-models.md) describes configuration and model selection.

## Physical scope

| Selector | Description | Required ion–gas data |
| --- | --- | --- |
| `NoCollisions` | No gas momentum exchange | None |
| `Friction` | Deterministic mobility-based drag | Reduced mobility |
| `Friction` with OU | Mobility-based relaxation and thermal noise | Reduced mobility and a positive bath temperature |
| `HSS` | Isotropic elastic hard-sphere scattering | Event cross section and neutral mass |
| `GR-HSS` | Elastic impulse at the first contact of rigid atomic sites | Resolved ion and neutral geometries and one complete vdW radius set |
| `InteractionPotentialModel` | Momentum kicks sampled from offline scattering trajectories | Compatible HDF5 tables for the ion and neutral gas |

`HSD` (also selected by `HardSphere`) and `Langevin` are rejected in trajectory
simulations, with or without OU. Their production relaxation laws are not
established. `EHSS` remains a legacy selector alias for GR-HSS; legacy EHSS
cross sections and sample files do not supply its rigid-site scattering data.

The collision selector is global. Gas conditions may vary by domain.
Implementation tests and historical thermalization results do not establish
quantitative transport accuracy for every ion, gas, field or timestep. Driven
HSS transport convergence and quantitative TWIMS convergence remain unestablished
for the investigated release scope. The approved SE/ME comparison covers the SE
arrival median and ME median/active fraction; the ME mean-energy discrepancy
remains unresolved. Full acceptance of the corrected v1.2 source is pending.

## Mobility-based friction

For velocity **v**, gas flow **u**, mass m and charge q, the drag is

```text
F_drag = -m gamma (v-u),          gamma = |q|/(m K).
```

The implemented conversion from the species reduced mobility is

```text
K = (mobility_cm2Vs * 1e-4) * (N0/N) * sqrt(T0/max(T,1 K)),
N0 = 2.6867811e25 m^-3,         T0 = 273.15 K.
```

K is in m²/(V s). This is the source's density and temperature scaling convention;
it does not introduce measured high-field or temperature-dependent mobility.
For a constant uniform field and gas flow, the steady drift relative to the gas
has magnitude K|E|. Pure friction gives no thermal diffusion. Distributions
introduced by injection or varying fields are not a prediction of collisional
peak broadening.

The single-gas damping calculation gives zero relaxation if mobility, mass or
number density is unavailable or nonpositive. Supply the intended mobility rather
than interpreting an undamped trajectory as successful gas transport. In mixtures,
the code estimates component mobilities from the reference mobility, cross-section
ratios and neutral masses, then applies Blanc's relation,
`1/K_mix = sum_i x_i/K_i`, over the collision bath. These estimates are not
independently measured component mobilities. A collision-inactive reaction
reservoir does not contribute to this bath.

## Ornstein–Uhlenbeck update

Set `physics.enable_ou_thermalization: true` with `Friction` to use one local OU
update. The separate deterministic damping force is omitted in this configuration.
For constant local gamma, temperature T and flow **u** over a collision interval h,

```text
v_new = u + exp(-gamma*h)(v_old-u)
        + sqrt((kB*T/m)*[-expm1(-2*gamma*h)]) * G,
```

where the three components of G are independent standard normal variates.
The equilibrium variance per velocity component is kBT/m. Gamma uses the same
mobility convention as friction. Invalid local parameters raise an error.

The velocity update is exact for this constant-coefficient OU problem. The whole
trajectory uses a split operator: conservative propagation precedes the velocity
update. The CPU path selects the thermodynamic cache at macrostep start and
resolves flow at the accepted position in that domain. Domain transfer is finalized
after gas physics. Fields, flow gradients and gas interfaces therefore still
require timestep convergence. OU cannot be combined with HSS, GR-HSS, IPM or
`NoCollisions`; an OU override does not enable these combinations.

## Finite-step event selection

HSS, GR-HSS and IPM sample the neutral velocity before calculating the event rate:

```text
u_neutral = u_flow + sqrt(kB*T/m_neutral) * G,
v_rel = v_ion-u_neutral,
lambda = n * sigma_event * |v_rel|,
P_event = 1-exp(-lambda*h).
```

One handler call accepts at most one event. The sampled neutral is reused in that
event. HSS and online GR-HSS support mixtures by sampling each collision-active
component separately, summing `lambda_i`, and selecting the component with
probability `lambda_i/sum_j lambda_j`. This finite-step sampling procedure is an
approximation to continuous collision kinetics; it does not sample an exact
physical collision time.

After deterministic propagation, the engine applies equal collision subintervals
at the accepted position. With `collision_subcycles_per_step = n_sub` and
`collision_multi_event_mode = false`, h is the accepted elapsed time divided by
n_sub. Multi-event mode uses the larger of n_sub and
`collision_max_events_per_step`. Defaults are 1, false and 16, respectively.
The last key is a minimum number of subintervals in multi-event mode, not a
continuous-time event cap. External-force propagation is not repeated between
these collision updates.

For a fixed rate, put mu=lambda*h. The accepted mean count per interval is
`1-exp(-mu)` rather than mu; the relative count deficit is
`1-(1-exp(-mu))/mu = mu/2 + O(mu^2)`. This estimate does not bound drift,
diffusion or field-driven trajectories. Reduce both the global timestep and
collision interval and check the actual observable. Collision subcycling cannot
compensate for unresolved RF motion, gradients or boundary crossings.

## HSS

HSS uses a constant event area for each ion–neutral pair and isotropic outgoing
relative velocity in the center-of-mass frame. If M is the ion mass and m the
neutral mass,

```text
V_cm = (M*v_ion+m*u_neutral)/(M+m),
v_ion_new = V_cm + [m/(M+m)] * |v_rel| * e,
```

where **e** is uniform on the sphere. The corresponding two-body construction
conserves momentum and kinetic energy. The neutral is a prescribed bath sample
and is not propagated after the collision. There are no internal excitations,
chemical reactions or long-range forces in this scattering kernel.

The species `CCS_HSS[gas]` entry, in Å², supplies the gas-specific event area.
The single-gas fallback starts from `CCS_A2`. If a different `CCS_reference_gas`
is available, the code can estimate the target area by subtracting the reference
gas radius from `sqrt(sigma_ref/pi)` and adding the target gas radius before
squaring. This geometric conversion is a heuristic. In mixtures, a positive
component `cross_section_m2` supplies an initial area, otherwise the ion's generic
area is used; an available species `CCS_HSS[gas]` takes precedence, and reference-gas
derivation may also replace the initial area when no gas-specific entry exists. Missing usable
area raises an error in the mixture path; the single-gas handler returns without
a collision when its resolved area is nonpositive. Species areas are converted with `1 Å² = 1e-20 m²`;
the component key `cross_section_m2` already uses SI units.

The runtime does not derive an energy- or temperature-dependent HSS area from the
reference-condition metadata. A mobility-derived CCS is a transport quantity;
using it as a hard-sphere event area is a model assumption requiring comparison
under the intended gas conditions.

## GR-HSS

GR-HSS represents both partners by rigid atomic sites. Site contact distances are
sums of Mantina-2009 vdW radii, or radii from one complete custom set. Built-in
neutral geometries cover monatomic He, Ne, Ar, Kr and Xe. Molecular neutrals require
`physics.gr_hss.neutral_geometries_file`. The ion requires its resolved geometry.
No LJ-radius, generic CCS or legacy EHSS fallback supplies missing geometry.

Online GR-HSS deterministically estimates and caches the mean projected union
area of the resolved pair. This orientation-averaged area controls the event rate.
For an accepted event, the enclosing-disk rejection procedure samples impact
positions and configurations conditional on collision. The earliest atomic-site
contact receives one elastic specular impulse. It does not propagate subsequent
contacts or molecular rotation. Neutral thermal sampling and impulses use the
mass of the resolved neutral geometry.

The released v1.1.5 online correction adds a uniform roll about the incident
relative-velocity axis. Together with the other orientation draws, it removes
the fixed transverse-frame orientation of the earlier online construction.
It changes the online RNG sequence. It does not add rotational dynamics or
establish improved transport accuracy.

A species `gr_hss_precompute_file` may instead refer to a compatible version-2
JSON table. The mean rate area is the arithmetic mean of stored projected areas.
An event selects a stored orientation with area weighting, samples the stored
scattering-angle distribution and reconstructs an independent uniform azimuth.
That path already reconstructs its azimuth and does not receive the new online
roll. The singular precompute input is accepted only with exactly one
collision-active neutral; mixtures use online geometry. Incompatible tables fail.

The projected area is an event-rate quantity. Geometry changes the distribution
of impulses but does not make GR-HSS a long-range interaction-potential model.
Thermalization and symmetry tests do not establish superior mobility or CCS
accuracy relative to HSS for an arbitrary molecule.

## Interaction-potential models

IPM integrates classical scattering trajectories offline, then samples their
momentum kicks during the instrument simulation. Classical trajectory methods
for CCS and collision integrals are established in MOBCAL/MobCal-MPI, IMoS,
Collidoscope and CoSIMS; see [Related software](https://github.com/ICARION-Project/ICARION/blob/main/docs/RELATED_SOFTWARE.md).
ICARION retains a distribution of momentum transfers for each stored orientation
and relative-speed bin, rather than one transfer per cell.

The species key `ipm_samples_file` names a version-1 HDF5 table. Its gas identity
must match the domain. At most one collision-active mixture component is supported;
reaction-only reservoirs may coexist. Multiple collision-active components fail.
There is no automatic switch to HSS when data are missing or speed coverage is
insufficient.

The runtime samples stored orientations uniformly by index (`random`, default),
or uses `ipm_fixed_orientation_index` with `ipm_orientation_mode: "fixed"`.
Between log-speed bins it randomly chooses a neighboring bin with weights linear
in log speed. The absolute kick belongs to the selected bin's speed. Below or
above coverage it uses the end bin and warns for sufficiently large departures.
Check convergence in bin density and coverage as well as orientation and impact
sampling.

The table separates `sigma_event_m2` from `sigma_mt_m2`. The former determines
collision probability. For elastic central scattering, the familiar transport
integral is

```text
sigma_mt = integral (1-cos(chi)) d sigma.
```

It weights deflection and is not generally the event area. Momentum kicks stored
in `dp_samples` or `dp_stats` are already sampled over impact-parameter area;
no second momentum-transfer factor is applied at runtime.

Full CDF tables contain `cdf_offsets`, `cdf_counts`, `cdf_values` and joint
three-component `dp_samples`. They preserve the stored joint kick distribution.
The optional compact `dp_stats` representation reconstructs kicks from moments
using Gaussian components and a random azimuth. It loses correlations, tails and
per-event kinematic bounds. Full CDF is the default production representation;
compact tables are for debugging or legacy compatibility.

The precompute tool defaults to `--orient-grid qmc`. It also accepts `random`,
`lebedev` and `rqmc`; runtime uniform index sampling does not consume Lebedev
weights. The released v1.1.4 additions include `--impact-grid rqmc` and
`--common-energy-samples`. All RQMC options and common energy samples require a
monatomic neutral and exclude scan-deflection mode. The shared samples correlate
estimates across speeds; scrambling changes sampling variance. Neither option
necessarily improves absolute accuracy. Metadata record the nondefault sampling
choices and revision; checkpoint reuse requires compatible inputs and settings.
The default sampling and historical compact-checkpoint interpretation are retained.

Cells record attempted, accepted and non-asymptotic rejected trajectories, plus
maximum energy-step and cumulative-energy errors. The default rejection threshold
`--max-non-asymptotic-frac` is 0.005. Stored distributions contain accepted
asymptotic trajectories only. Require zero rejects for strict production tables;
a nonzero fraction introduces unresolved conditioning bias, and this threshold
does not bound error in transport moments. See the
[precomputation guide](../rtd/ipm-precomputation.md) for all inputs, potential
options, reproducibility metadata and checkpoint restrictions.

### Offline interaction potentials


For a gas probe position \(r\) and ion atom positions \(R_i\), the offline
trajectory integrator evaluates a sum of pair, polarization, and optional
quadrupole terms. Forces are computed as \(\mathbf{F} = -\nabla V\) from the
same potential.

For `--potential lj1264`, the (12,6) Lennard-Jones potential is used:

$$
V_{\mathrm{LJ}}(r) =
\sum_i \left[
\frac{C_{12,i}}{\lvert r - R_i \rvert^{12}}
-
\frac{C_{6,i}}{\lvert r - R_i \rvert^6}
\right]
$$

where \(C_{12,i} = 4\epsilon_i\sigma_i^{12}\) and
\(C_{6,i} = 4\epsilon_i\sigma_i^6\) after the selected mixing rule has been
applied to the Lennard-Jones parameters.

For `--potential exp6`, the modified Buckingham potential is used:

$$
V_{\mathrm{Exp6}}(r) =
\sum_i \epsilon_i
\left[
A\exp(-\beta\rho_i) - B\rho_i^{-6}
\right],
\qquad
\rho_i = \frac{\lvert r - R_i \rvert}{\sigma_i}
$$

with \(A = 1.84 \times 10^5\), \(B = 2.25\), and \(\beta = 12\) in the current
precompute tool. The `mmff_reij` parameter path supplies MMFF-style \(R^*_{ij}\)
and \(e_{ij}\) values for this Exp-6 form.

Polarization can be disabled (`none`), summed from atom-centered partial-charge
terms (`partial`), represented by one net charge at the ion center (`total`), or
calculated from the combined electric field of explicit charges (`pairwise`).
When partial charges are absent, `partial` and `pairwise` use a net center charge. This term is added to the chosen interaction
potential (Lennard-Jones or modified Buckingham):

$$
V_{\mathrm{pol,atom}}(r) =
\sum_i -\frac{C_{4,i}}{\lvert r - R_i \rvert^4}
$$

$$
V_{\mathrm{pol,field}}(r) =
-\frac{1}{2}\alpha_{\mathrm{SI}}\lvert E(r) \rvert^2
$$

The sum of atom-centered terms omits cross terms between charge fields. The
field-squared expression retains them. The damped atom-centered form replaces \(\lvert r - R_i \rvert^2\) by
\(\lvert r - R_i \rvert^2 + a_{\mathrm{damp}}^2\) at short range. The `pairwise`
mode reconstructs the electric field from explicit ion charges at the gas position; for anisotropic
`N2`, the scalar polarizability can be replaced by parallel/perpendicular tensor
components relative to the sampled gas axis.

For diatomic `N2`, the pair interaction is evaluated at the two gas sites along
the sampled molecular axis, while polarization and optional quadrupole terms are
evaluated at the molecular probe position. The optional quadrupole term is
represented by the Coulomb interaction between ion partial charges and the
predefined off-center/center gas charges.

Here the field-squared expression uses SI polarizability. A polarizability volume in m³ is converted using `alpha_SI = 4*pi*epsilon_0*alpha_volume`.

## Execution and diagnostics

GR-HSS and IPM use CPU collision handlers. A GPU request for GR-HSS is recorded
as a whole-handler CPU fallback; HSS is not substituted. HSS has an optional CUDA
handler in GPU builds. Availability of that path does not establish hardware
parity or application accuracy; use the [GPU build guide](../rtd/installation.md#optional-gpu-build) for its scope.

Deep collision diagnostics record finite-step attempts, accepted events and
model-specific cross sections; see [Output files](../rtd/output-files.md).
HSS records its area as both `sigma_event_m2` and `sigma_mt_m2`, consistent with
isotropic elastic scattering. GR-HSS records its event area and leaves the
uncomputed `sigma_mt_m2` as NaN. IPM supplies both table quantities. OU updates
are relaxation/noise updates and must not be interpreted as binary-event counts.
Optional `ipm_vrel_log_prefix` and `ipm_momentum_log_prefix` produce IPM CSV
diagnostics. An observed event count alone cannot validate a transport model.

## References

- [Schaefer, Jašík and Španěl, ICARION framework paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13651595/) (2026). Its validation applies to the reported source and configurations.
- Mason, E. A. and McDaniel, E. W., *Transport Properties of Ions in Gases* (1988).
- Revercomb, H. E. and Mason, E. A., “Theory of plasma chromatography/gaseous electrophoresis”, *Analytical Chemistry* (1975).
- See [IPM precomputation](../rtd/ipm-precomputation.md) for potential parameters and related methods.
