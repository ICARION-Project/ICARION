#!/usr/bin/env python3
# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
"""
Generate performance benchmark suite

Validates computational performance and scaling:
1. Ion count scaling (N = 100, 1k, 10k, 100k)
2. Collision model overhead (None, HSS, EHSS, Friction)
3. Space charge overhead (Direct vs Grid)
4. OpenMP scaling (1-8 threads)
"""

import argparse
import json
from pathlib import Path

# Output directory
SCRIPT_DIR = Path(__file__).resolve().parent
VALIDATION_ROOT = SCRIPT_DIR.parent.parent
OUT_DIR = VALIDATION_ROOT / "configs" / "performance"

# Benchmark parameters
BENCHMARK_TIME_S = 10e-6  # 10 µs (short for benchmarking)
DT_S = 1e-9  # 1 ns
WRITE_INTERVAL = 10000  # Minimal I/O overhead

TEMPERATURE_K = 300.0
PRESSURE_PA = 1000.0  # 1 kPa for collision benchmarks
VACUUM_PRESSURE_PA = 1e-6  # Positive floor to satisfy validators
SPACE_CHARGE_PRESSURE_PA = 1e-6
DEFAULT_INSTRUMENT = "NoFixedInstrument"
MIXED_PHYSICS_PRESSURE_PA = 100.0
LONG_DURATION_TIME_S = 100e-6  # 100 µs sustained runs
MIXED_PHYSICS_TIME_S = 50e-6  # 50 µs for coupled physics tests

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="New directory for generated configurations; must not exist")
    args = parser.parse_args(argv)
    OUT_DIR = args.output_dir.resolve()
    OUT_DIR.mkdir(parents=True, exist_ok=False)

    print("\n" + "="*80)
    print("Performance Benchmark Suite Generator")
    print("="*80)
    print("Validates computational performance and scaling")
    print("="*80 + "\n")

    configs_generated = 0

    # ============================================================================
    # BENCHMARK 1: Ion Count Scaling (Collisionless baseline)
    # ============================================================================

    print("BENCHMARK 1: Ion Count Scaling (Collisionless)")
    print("-" * 60)

    ION_COUNTS = [100, 1000, 10000, 100000]

    for n_ions in ION_COUNTS:
        config = {
            "simulation": {
                "total_time_s": BENCHMARK_TIME_S,
                "dt_s": DT_S,
                "write_interval": WRITE_INTERVAL,
                "integrator": "RK4",
                "enable_gpu": False,
                "enable_openmp": True,
                "rng_seed": 42
            },
            "physics": {
                "collision_model": "NoCollisions",
                "enable_space_charge": False,
                "enable_reactions": False
            },
            "species_database": str(VALIDATION_ROOT.parent / "data/species_database_v1.json"),
            "output": {
                "folder": str(OUT_DIR / "results"),
                "trajectory_file": f"scaling_baseline_N{n_ions}.h5",
                "print_progress": True
            },
            "ions": {
                "species": [
                    {
                        "species_id": "H3O+",
                        "count": n_ions,
                        "position": {
                            "type": "uniform_box",
                            "min": [0.0, 0.0, 0.0],
                            "max": [0.01, 0.01, 0.01]
                        },
                        "velocity": {
                            "type": "thermal",
                            "temperature_K": TEMPERATURE_K
                        }
                    }
                ]
            },
            "domains": [{
                "name": f"Baseline scaling (N={n_ions})",
                "instrument": DEFAULT_INSTRUMENT,
                "geometry": {
                    "type": "box",
                    "dimensions": [0.01, 0.01, 0.01],
                    "origin_m": [0.0, 0.0, 0.0]
                },
                "env": {
                    "gas_species": "He",
                    "temperature_K": TEMPERATURE_K,
                    "pressure_Pa": VACUUM_PRESSURE_PA,
                    "gas_velocity_m_s": [0.0, 0.0, 0.0]
                },
                "fields": {}
            }]
        }

        out_file = OUT_DIR / f"scaling_baseline_N{n_ions}.json"
        with open(out_file, 'w') as f:
            json.dump(config, f, indent=2)

        configs_generated += 1

        print(f"✅ N = {n_ions:6d} ions (collisionless baseline)")
        print(f"   Expected: O(N) scaling")

    print(f"\nGenerated {len(ION_COUNTS)} baseline configs")

    # ============================================================================
    # BENCHMARK 2: Collision Model Overhead
    # ============================================================================

    print("\n" + "="*80)
    print("BENCHMARK 2: Collision Model Overhead")
    print("-" * 60)

    COLLISION_MODELS = ["None", "HSS", "EHSS", "Friction"]
    N_IONS_COLLISION = 10000

    for model in COLLISION_MODELS:
        config = {
            "simulation": {
                "total_time_s": BENCHMARK_TIME_S,
                "dt_s": DT_S,
                "write_interval": WRITE_INTERVAL,
                "integrator": "RK4",
                "enable_gpu": False,
                "enable_openmp": True,
                "rng_seed": 42
            },
            "physics": {
                "collision_model": "NoCollisions" if model == "None" else model,
                "enable_space_charge": False,
                "enable_reactions": False
            },
            "species_database": str(VALIDATION_ROOT.parent / "data/species_database_v1.json"),
            "output": {
                "folder": str(OUT_DIR / "results"),
                "trajectory_file": f"collision_overhead_{model}_N{N_IONS_COLLISION}.h5",
                "print_progress": True
            },
            "ions": {
                "species": [
                    {
                        "species_id": "H3O+" if model != "EHSS" else "PentanalH+",
                        "count": N_IONS_COLLISION,
                        "position": {
                            "type": "uniform_box",
                            "min": [0.0, 0.0, 0.0],
                            "max": [0.01, 0.01, 0.01]
                        },
                        "velocity": {
                            "type": "thermal",
                            "temperature_K": TEMPERATURE_K
                        }
                    }
                ]
            },
            "domains": [{
                "name": f"Collision overhead ({model})",
                "instrument": DEFAULT_INSTRUMENT,
                "geometry": {
                    "type": "box",
                    "dimensions": [0.01, 0.01, 0.01],
                    "origin_m": [0.0, 0.0, 0.0]
                },
                "env": {
                    "gas_species": "He",
                    "temperature_K": TEMPERATURE_K,
                    "pressure_Pa": PRESSURE_PA if model != "None" else VACUUM_PRESSURE_PA,
                    "gas_velocity_m_s": [0.0, 0.0, 0.0]
                },
                "fields": {}
            }]
        }

        out_file = OUT_DIR / f"collision_overhead_{model}_N{N_IONS_COLLISION}.json"
        with open(out_file, 'w') as f:
            json.dump(config, f, indent=2)

        configs_generated += 1

        overhead = {
            "None": "0%",
            "HSS": "~10%",
            "EHSS": "~800%",
            "Friction": "~5%"
        }

        print(f"✅ {model:10s} (N={N_IONS_COLLISION})")
        print(f"   Expected overhead: {overhead[model]}")

    print(f"\nGenerated {len(COLLISION_MODELS)} collision overhead configs")

    # ============================================================================
    # BENCHMARK 3: Space Charge Overhead
    # ============================================================================

    print("\n" + "="*80)
    print("BENCHMARK 3: Space Charge Overhead")
    print("-" * 60)

    # Direct solver (N < 1000)
    N_DIRECT = [100, 500]
    # Grid solver (N >= 1000)
    N_GRID = [1000, 5000, 10000]

    for n_ions in N_DIRECT + N_GRID:
        for sc_enabled in [False, True]:
            config = {
                "simulation": {
                    "total_time_s": BENCHMARK_TIME_S,
                    "dt_s": DT_S,
                    "write_interval": WRITE_INTERVAL,
                    "integrator": "RK4",
                    "enable_gpu": False,
                    "enable_openmp": True,
                    "rng_seed": 42
                },
                "physics": {
                    "collision_model": "NoCollisions",
                    "enable_space_charge": sc_enabled,
                    "enable_reactions": False
                },
                "species_database": str(VALIDATION_ROOT.parent / "data/species_database_v1.json"),
                "output": {
                    "folder": str(OUT_DIR / "results"),
                    "trajectory_file": f"spacecharge_overhead_{'on' if sc_enabled else 'off'}_N{n_ions}.h5",
                    "print_progress": True
                },
                "ions": {
                    "species": [
                        {
                            "species_id": "H3O+",
                            "count": n_ions,
                            "position": {
                                "type": "uniform_box",
                                "min": [0.0, 0.0, 0.0],
                                "max": [0.01, 0.01, 0.01]
                            },
                            "velocity": {
                                "type": "thermal",
                                "temperature_K": TEMPERATURE_K
                            }
                        }
                    ]
                },
                "domains": [{
                    "name": f"Space charge {'ON' if sc_enabled else 'OFF'} (N={n_ions})",
                    "instrument": DEFAULT_INSTRUMENT,
                    "geometry": {
                        "type": "box",
                        "dimensions": [0.01, 0.01, 0.01],
                        "origin_m": [0.0, 0.0, 0.0]
                    },
                    "env": {
                        "gas_species": "He",
                        "temperature_K": TEMPERATURE_K,
                        "pressure_Pa": SPACE_CHARGE_PRESSURE_PA,
                        "gas_velocity_m_s": [0.0, 0.0, 0.0]
                    },
                    "fields": {}
                }]
            }

            out_file = OUT_DIR / f"spacecharge_overhead_{'on' if sc_enabled else 'off'}_N{n_ions}.json"
            with open(out_file, 'w') as f:
                json.dump(config, f, indent=2)

            configs_generated += 1

    print(f"✅ Direct solver: N={N_DIRECT} (SC on/off)")
    print(f"   Expected: O(N²) overhead")
    print(f"✅ Grid solver: N={N_GRID} (SC on/off)")
    print(f"   Expected: O(N log N) overhead")

    print(f"\nGenerated {2*(len(N_DIRECT) + len(N_GRID))} space charge configs")

    # ============================================================================
    # BENCHMARK 4: Long-duration Baseline Scaling
    # ============================================================================

    print("\n" + "="*80)
    print("BENCHMARK 4: Long-duration Baseline Scaling")
    print("-" * 60)

    LONG_ION_COUNTS = [10000, 50000, 100000]

    for n_ions in LONG_ION_COUNTS:
        config = {
            "simulation": {
                "total_time_s": LONG_DURATION_TIME_S,
                "dt_s": DT_S,
                "write_interval": WRITE_INTERVAL,
                "integrator": "RK4",
                "enable_gpu": False,
                "enable_openmp": True,
                "rng_seed": 42
            },
            "physics": {
                "collision_model": "NoCollisions",
                "enable_space_charge": False,
                "enable_reactions": False
            },
            "species_database": str(VALIDATION_ROOT.parent / "data/species_database_v1.json"),
            "output": {
                "folder": str(OUT_DIR / "results"),
                "trajectory_file": f"scaling_longrun_N{n_ions}.h5",
                "print_progress": True
            },
            "ions": {
                "species": [
                    {
                        "species_id": "H3O+",
                        "count": n_ions,
                        "position": {
                            "type": "uniform_box",
                            "min": [0.0, 0.0, 0.0],
                            "max": [0.01, 0.01, 0.01]
                        },
                        "velocity": {
                            "type": "thermal",
                            "temperature_K": TEMPERATURE_K
                        }
                    }
                ]
            },
            "domains": [{
                "name": f"Long baseline scaling (N={n_ions})",
                "instrument": DEFAULT_INSTRUMENT,
                "geometry": {
                    "type": "box",
                    "dimensions": [0.01, 0.01, 0.01],
                    "origin_m": [0.0, 0.0, 0.0]
                },
                "env": {
                    "gas_species": "He",
                    "temperature_K": TEMPERATURE_K,
                    "pressure_Pa": VACUUM_PRESSURE_PA,
                    "gas_velocity_m_s": [0.0, 0.0, 0.0]
                },
                "fields": {}
            }]
        }

        out_file = OUT_DIR / f"scaling_longrun_N{n_ions}.json"
        with open(out_file, 'w') as f:
            json.dump(config, f, indent=2)

        configs_generated += 1
        print(f"✅ Long baseline N={n_ions}")

    print(f"Generated {len(LONG_ION_COUNTS)} long-duration configs")

    # ============================================================================
    # BENCHMARK 5: Mixed Physics Scaling (Collisions + Space Charge)
    # ============================================================================

    print("\n" + "="*80)
    print("BENCHMARK 5: Mixed Physics Scaling (HSS + Space Charge)")
    print("-" * 60)

    MIXED_ION_COUNTS = [5000, 20000, 100000]

    for n_ions in MIXED_ION_COUNTS:
        config = {
            "simulation": {
                "total_time_s": MIXED_PHYSICS_TIME_S,
                "dt_s": DT_S,
                "write_interval": WRITE_INTERVAL,
                "integrator": "RK4",
                "enable_gpu": False,
                "enable_openmp": True,
                "rng_seed": 42
            },
            "physics": {
                "collision_model": "HSS",
                "enable_space_charge": True,
                "enable_reactions": False
            },
            "species_database": str(VALIDATION_ROOT.parent / "data/species_database_v1.json"),
            "output": {
                "folder": str(OUT_DIR / "results"),
                "trajectory_file": f"scaling_mixedphysics_N{n_ions}.h5",
                "print_progress": True
            },
            "ions": {
                "species": [
                    {
                        "species_id": "H3O+",
                        "count": n_ions,
                        "position": {
                            "type": "uniform_box",
                            "min": [0.0, 0.0, 0.0],
                            "max": [0.01, 0.01, 0.01]
                        },
                        "velocity": {
                            "type": "thermal",
                            "temperature_K": TEMPERATURE_K
                        }
                    }
                ]
            },
            "domains": [{
                "name": f"Mixed physics scaling (N={n_ions})",
                "instrument": DEFAULT_INSTRUMENT,
                "geometry": {
                    "type": "box",
                    "dimensions": [0.01, 0.01, 0.01],
                    "origin_m": [0.0, 0.0, 0.0]
                },
                "env": {
                    "gas_species": "He",
                    "temperature_K": TEMPERATURE_K,
                    "pressure_Pa": MIXED_PHYSICS_PRESSURE_PA,
                    "gas_velocity_m_s": [0.0, 0.0, 0.0]
                },
                "fields": {}
            }]
        }

        out_file = OUT_DIR / f"scaling_mixedphysics_N{n_ions}.json"
        with open(out_file, 'w') as f:
            json.dump(config, f, indent=2)

        configs_generated += 1
        print(f"✅ Mixed physics N={n_ions}")

    print(f"Generated {len(MIXED_ION_COUNTS)} mixed-physics configs")

    print("\n" + "="*80)
    print(f"Total configurations: {configs_generated}")
    print(f"Output: {OUT_DIR}")
    print("\nBenchmark categories:")
    print("  1. Ion count scaling (4 configs) - O(N) baseline")
    print("  2. Collision overhead (4 configs) - HSS ~10%, EHSS ~800%")
    print("  3. Space charge overhead (10 configs) - Direct O(N²), Grid O(N log N)")
    print("  4. Long-duration baseline (3 configs) - sustained throughput")
    print("  5. Mixed physics (3 configs) - HSS collisions + space charge")
    print("\nExpected timings (approximate):")
    print("  Baseline (N=10k, 10µs): ~0.1 s")
    print("  HSS collision: ~0.11 s (+10%)")
    print("  EHSS collision: ~0.8 s (+800%)")
    print("  Space charge Direct (N=500): ~0.5 s")
    print("  Space charge Grid (N=10k): ~0.3 s")
    print("  Long baseline (N=100k, 100µs): ~12 s")
    print("  Mixed physics (N=100k, 50µs): ~8 s")
    print("\nNext steps:")
    print("  1. Run: for cfg in configs/performance/*.json; do")
    print("             time icarion_main $cfg; done")
    print("  2. Analyze: python3 analyze_performance.py")
    print("  3. Generate scaling plots and overhead tables")
    print("="*80 + "\n")


if __name__ == "__main__":
    main()
