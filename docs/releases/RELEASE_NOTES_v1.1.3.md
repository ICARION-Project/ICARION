# ICARION v1.1.3

ICARION v1.1.3 makes geometry-resolved single-contact hard-sphere scattering
(GR-HSS) the canonical name and implements a strict, reproducible multi-site
geometry model for ions and neutral gases.

## Scientific model

- Ion incidence is sampled uniformly on `S²`; a molecular neutral orientation
  is sampled uniformly on `SO(3)` for each independent encounter.
- Every ion-neutral atomic-site pair is tested. The earliest contact receives
  one elastic, frictionless impulse. No rotational state is propagated.
- Pair contact distance is `r_ion + r_neutral`. Both radii come from the same
  built-in Mantina-2009 set or one complete custom parameter set.
- The collision frequency uses a deterministic, cached orientation-averaged
  projected area. Accepted events remain geometry-resolved and sample
  collision-conditioned orientations in proportion to projected area.
- He, Ne, Ar, Kr, and Xe are built-in one-site neutrals. Molecular neutral gases require an
  explicit rigid-site geometry manifest.

## Compatibility and migration

`EHSS` remains accepted as a case-insensitive input alias, but logs, new files,
and HDF5 metadata use `GR-HSS`. The alias selects the same strict physics; it
does not restore the old numerical path.

Legacy `CCS_EHSS`, `EHSS_samples_file`, and `EHSS_offline_samples_file` data are
not silent fallbacks. Historical EHSS tools remain available for reproduction,
but their output is not strict `icarion-gr-hss-offline-samples` version 2. A
species can select a compatible strict file with `gr_hss_precompute_file`;
otherwise GR-HSS samples resolved geometry online.

The singular v1.1.3 precompute field is fail-closed for gas mixtures: a run
with multiple collision-active neutrals must use online geometry. Offline event
hazards use the mean stored area, after which orientations are selected
proportional to their projected area, matching the online two-stage model.

Strict GR-HSS cannot be selected through the experimental CUDA collision
helper in this release. The application uses the complete CPU reference
handler; the historical CUDA geometry kernel is reachable only through the
explicit developer-facing `LEGACY-EHSS` helper mode.

Deep collision event output distinguishes `sigma_event_m2`, the cross section
used in the Poisson event hazard, from `sigma_mt_m2`. GR-HSS reports its mean
projected geometric area only as `sigma_event_m2` and writes NaN for
`sigma_mt_m2`, because it does not calculate a true per-event momentum-transfer
cross section.

See `examples/ims/ims_gr_hss_basic.json` for a minimal He configuration.

## Reproducibility

Simulation HDF5 output records original and canonical model names, actual
backend and fallback count, vdW snapshots and hashes, resolved geometries and
hashes, and strict precompute identities. Portable names and embedded content
replace absolute paths as reproducibility identities.

## GPU status

Multi-site GR-HSS uses the CPU reference handler in v1.1.3, including when GPU
execution is requested. The fallback is explicit in runtime provenance. The
legacy CUDA helper remains buildable, but this release does not claim a real
multi-site CUDA kernel or event-level parity. HSS and interaction-potential
execution are unaffected.

## Scope

This release does not add rotational energy transfer, partial custom vdW
overlays, effective molecular-radius fallbacks, or bundled regenerated
scientific precompute tables.
