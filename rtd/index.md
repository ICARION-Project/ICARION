# ICARION

**ICARION** (*Ion Collision And Reaction IntegratiON*) is a modular framework for ion trajectory simulations in mass spectrometry, ion mobility spectrometry and ion optics.

Ion motion is calculated in electric and magnetic fields and neutral gases. Simulations can include ion-neutral collisions, ion-molecule reactions and space charge, depending on the selected models. Instrument regions such as drift cells, trapped IMS regions, RF quadrupoles, time-of-flight sections, linear ion traps, Orbitraps and FT-ICR can be combined in a single simulation.

Simulations are defined in JSON configuration files. Trajectories and simulation metadata are stored in HDF5. The collision models, reactions, fields and integrators can be configured separately.

## Start here

New users should begin with:

1. [Installation](installation.md)
2. [Release packages and launcher](release-packages.md)
3. [First simulation](first-simulation.md)
4. [CLI reference](cli-reference.md)
5. [Configuration](configuration.md)
6. [Output files](output-files.md)

For common first-run problems, see [Troubleshooting](troubleshooting.md).

## Simulation methods

- [Collision models](collision-models.md) and [interaction-potential precomputation](ipm-precomputation.md) describe ion-neutral scattering and mobility-based models.
- [Reactions](reactions.md) describes ion chemistry and rate coefficients.
- [Fields and waveforms](fields-waveforms.md) describes analytical electric and magnetic fields and time-dependent voltages.
- [Multi-domain simulations](multi-domain.md) and [boundary conditions](boundary-conditions.md) describe coupled instrument regions and ion transport between them.
- [Space charge](space-charge.md) describes the available models and their limitations.
- [Examples](examples.md) provides configurations for different instruments and physical models.

## Electrostatic field calculations

The [Geometry Builder and FieldSolver](fieldsolver.md) calculate electric fields for axisymmetric and three-dimensional geometries. Fields can be exported to Cartesian grids or evaluated directly from native tetrahedral coefficients in supported configurations. For complex geometries, we strongly recommend [P2 tetrahedral finite elements](fieldsolver-p2.md) and convergence tests for the intended application.

See [Validation](validation.md) for numerical and physical tests and their scope.

## Citation

If you use ICARION in scientific work, please cite the article and the software version used:

Christoph Schaefer, Juraj Jašík and Patrik Španěl. [ICARION: A Modular Framework for Ion Trajectory Simulation in Electric Fields and Neutral Gas Environments](https://doi.org/10.1021/jasms.6c00235). *Journal of the American Society for Mass Spectrometry* **37** (10), 2483–2496 (2026). DOI: 10.1021/jasms.6c00235.

The [software archive](https://doi.org/10.5281/zenodo.20599037) and [GitHub repository](https://github.com/ICARION-Project/ICARION) provide software release information. Record the exact version used in your simulations.
