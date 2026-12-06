// ICARION: Ion Collision And Reaction IntegratiON
// SPDX-License-Identifier: GPL-3.0-only
// Copyright (c) 2026 Christoph Schaefer
/**
 * @file CollisionKernels.h
 * @brief Low-level collision physics kernels
 * 
 * Stateless collision routines (no I/O/config). Inputs are pre-collision
 * velocities/parameters; outputs are post-collision velocities. SI units.
 */

#pragma once

#include "core/types/Vec3.h"
#include "core/types/IonState.h"
#include "core/types/CollisionTypes.h"  // For PhysicsRng
#include <cstddef>
#include <vector>

namespace ICARION::physics::collision_core {

/**
 * @brief Low-level collision physics kernels
 * 
 * Pure collision algorithms with no dependencies on configuration or I/O.
 * All methods are static and stateless.
 */
class CollisionKernels {
public:
    struct GrHssOrientation {
        Vec3 incident_direction_ion_frame;
        double neutral_rotation_ion_frame[3][3];
    };

    struct GrHssContact {
        bool hit = false;
        std::size_t ion_site_index = 0;
        std::size_t neutral_site_index = 0;
        double trajectory_coordinate_m = 0.0;
        Vec3 normal_ion_frame{0.0, 0.0, 0.0};
    };

    struct GrHssCollisionResult {
        bool hit = false;
        Vec3 ion_velocity_lab{0.0, 0.0, 0.0};
    };

    /** Sample the non-redundant relative configuration S² x SO(3). */
    static GrHssOrientation sample_gr_hss_orientation(PhysicsRng& rng);

    /**
     * Find the first additive-radius contact along an ion COM trajectory.
     *
     * The ion geometry is fixed in its body frame. The neutral geometry is
     * rotated into that frame and its COM is at the origin. At longitudinal
     * coordinate s the ion COM is at impact_offset + s*incident_direction.
     * impact_offset must be perpendicular to incident_direction.
     */
    static GrHssContact find_gr_hss_first_contact(
        const std::vector<Vec3>& ion_site_centers,
        const std::vector<double>& ion_site_radii,
        const std::vector<Vec3>& neutral_site_centers,
        const std::vector<double>& neutral_site_radii,
        const Vec3& incident_direction_ion_frame,
        const double neutral_rotation_ion_frame[3][3],
        const Vec3& impact_offset_ion_frame
    );

    /** Apply one frictionless elastic impulse with an already resolved azimuth,
     *  including contacts reconstructed by the precomputed GR-HSS path. */
    static Vec3 gr_hss_single_contact_velocity(
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass,
        const Vec3& incident_direction_ion_frame,
        const Vec3& contact_normal_ion_frame
    );

    /** Sample the missing laboratory-frame roll for an online GR-HSS contact. */
    static Vec3 gr_hss_single_contact_velocity(
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass,
        const Vec3& incident_direction_ion_frame,
        const Vec3& contact_normal_ion_frame,
        PhysicsRng& rng
    );

    /**
     * Sample a collision-conditioned relative configuration and apply one
     * multi-site GR-HSS contact. Joint orientation/impact proposals use one
     * orientation-independent enclosing disk, so accepted orientations are
     * weighted by their projected collision area. Invalid inputs return
     * `hit == false`; positive-attempt exhaustion throws instead of silently
     * thinning an already accepted Poisson process.
     */
    static GrHssCollisionResult gr_hss_collision(
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass,
        const std::vector<Vec3>& ion_site_centers,
        const std::vector<double>& ion_site_radii,
        const std::vector<Vec3>& neutral_site_centers,
        const std::vector<double>& neutral_site_radii,
        PhysicsRng& rng,
        int max_attempts = 4096
    );

    /**
     * @brief Legacy v1.x EHSS collision with explicit molecular geometry
     * 
     * **Physics:** Explicit Hard-Sphere Scattering with geometry-resolved atom positions.
     * 
     * Algorithm:
     * 1. Transform to center-of-mass (COM) frame
     * 2. Randomly rotate neutral molecule geometry
     * 3. Sample impact parameter in plane perpendicular to relative velocity
     * 4. Check for collision with any atom in geometry
     * 5. Compute collision normal from contact point
     * 6. Perform specular reflection in COM frame
     * 7. Transform back to lab frame
     * 
     * @param v_ion_lab Ion velocity before collision [m/s] (lab frame)
     * @param v_neutral_lab Neutral molecule velocity [m/s] (lab frame)
     * @param ion_mass Ion mass [kg]
     * @param neutral_mass Neutral molecule mass [kg]
     * @param ion_radius Ion hard-sphere radius [m]
     * @param atom_centers Atom positions [m] in molecule frame
     * @param atom_radii Atomic hard-sphere radii [m]
     * @param rng Random number generator
     * @param max_attempts Maximum impact parameter sampling attempts (default: 256)
     * @param sigma_eff_m2 Effective cross-section [m²] for b_max estimation (optional)
     * 
     * @return Ion velocity after collision [m/s] (lab frame)
     * 
     * @pre atom_centers.size() == atom_radii.size() > 0
     * @pre All radii > 0, masses > 0
     * @pre max_attempts > 0
     * 
     * @post Momentum conserved in COM frame
     * @post Energy conserved (elastic collision)
     * 
     * @note Equivalent to old `collide_ehss_cpu_geometry_given_neutral()` from collisionHelpers.h
     */
    static Vec3 legacy_ehss_collision(
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass,
        double ion_radius,
        const std::vector<Vec3>& atom_centers,
        const std::vector<double>& atom_radii,
        PhysicsRng& rng,
        int max_attempts = 256,
        double sigma_eff_m2 = 0.0
    );

    /**
     * @brief Legacy v1.x EHSS collision with fixed molecular orientation
     *
     * Uses a caller-provided orientation (in collision-axis frame) instead of
     * drawing a random rotation internally. When force_hit is enabled, the
     * kernel resamples impact parameters until a collision is detected.
     */
    static Vec3 legacy_ehss_collision_with_orientation(
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass,
        double ion_radius,
        const std::vector<Vec3>& atom_centers,
        const std::vector<double>& atom_radii,
        const double orientation_axis_frame[3][3],
        PhysicsRng& rng,
        int max_attempts = 256,
        double sigma_eff_m2 = 0.0,
        bool force_hit = false
    );
    
    /**
     * @brief HSS collision (isotropic hard-sphere)
     * 
     * **Physics:** Isotropic hard-sphere scattering with no molecular geometry.
     * 
     * Algorithm:
     * 1. Transform to COM frame
     * 2. Sample random isotropic scattering direction (uniform solid angle)
     * 3. Preserve relative speed, change direction
     * 4. Transform back to lab frame
     * 
     * @param v_ion_lab Ion velocity before collision [m/s] (lab frame)
     * @param v_neutral_lab Neutral molecule velocity [m/s] (lab frame)
     * @param ion_mass Ion mass [kg]
     * @param neutral_mass Neutral molecule mass [kg]
     * @param rng Random number generator
     * 
     * @return Ion velocity after collision [m/s] (lab frame)
     * 
     * @pre masses > 0
     * 
     * @post Momentum conserved in COM frame
     * @post Energy conserved (elastic collision)
     * @post Scattering direction uniformly distributed on unit sphere
     * 
     * @note Equivalent to old `collide_hs_cpu()` from collisionHelpers.h
     */
    static Vec3 hss_collision(
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass,
        PhysicsRng& rng
    );
    
    /**
     * @brief Ornstein-Uhlenbeck velocity update (Langevin dynamics)
     * 
     * **Physics:** Stochastic thermalization via friction + thermal noise.
     * 
     * Full OU process: dv = -γ(v-u)dt + √(2γkBT/m) dW
     * Integrated solution: v(t+dt) = u + (v(t)-u)*exp(-γ*dt) + σ*N(0,1)
     * where σ² = (kBT/m)*(1 - exp(-2γ*dt))
     * 
     * @param ion_state Ion state (velocity will be modified in-place)
     * @param rng Random number generator
     * @param dt Timestep [s]
     * @param gamma Damping coefficient [1/s]
     * @param temperature_K Gas temperature [K]
     * @param gas_velocity_m_s Bulk gas velocity [m/s] (lab frame)
     * @param apply_damping If true, apply full OU (friction + diffusion).
     *                      If false, apply thermal kicks only (for use with DampingForce)
     * 
     * @pre gamma > 0, dt > 0, temperature_K > 0, ion_state.mass_kg > 0
     * 
     * @post Average velocity → gas_velocity_m_s (thermalization)
     * @post Velocity variance → kBT/m (thermal equilibrium)
     * 
     * @note Equivalent to old `apply_ou_velocity_kick()` from collisionHelpers.h
     */
    static void ou_velocity_update(
        IonState& ion_state,
        PhysicsRng& rng,
        double dt,
        double gamma,
        double temperature_K,
        const Vec3& gas_velocity_m_s,
        bool apply_damping = true
    );

private:
    static Vec3 gr_hss_contact_velocity_impl(
        const Vec3& v_ion_lab, const Vec3& v_neutral_lab,
        double ion_mass, double neutral_mass,
        const Vec3& incident_direction_ion_frame,
        const Vec3& contact_normal_ion_frame, PhysicsRng* rng);
    // Numerical safety thresholds (from old implementation)
    static constexpr double MIN_VELOCITY_MAG = 1e-12;      // m/s
    static constexpr double MIN_CONTACT_DIST_SQ = 1e-24;  // m²
    
    // Legacy v1.x EHSS algorithm parameters
    static constexpr int DEFAULT_MAX_ATTEMPTS = 256;
    static constexpr int BMAX_EXPANSION_ATTEMPT = 64;
    static constexpr double BMAX_EXPANSION_FACTOR = 1.5;
    
    // ========================================================================
    // Legacy v1.x EHSS internal data structures
    // ========================================================================
    
    /**
     * @brief Result of molecule rotation and impact parameter calculation
     */
    struct RotatedMolecule {
        std::vector<Vec3> atom_positions;  ///< Rotated atom positions
        double max_impact_parameter;        ///< Maximum impact parameter b_max
    };
    
    /**
     * @brief Impact geometry (tangent basis + neutral offset)
     */
    struct ImpactGeometry {
        Vec3 tangent1;          ///< First tangent vector (perpendicular to collision axis)
        Vec3 tangent2;          ///< Second tangent vector
        Vec3 neutral_offset;    ///< Neutral molecule offset in impact plane
    };
    
    /**
     * @brief Result of collision detection
     */
    struct CollisionResult {
        bool hit;               ///< True if collision occurred
        Vec3 contact_normal;    ///< Normal vector at contact point (points toward ion)
    };
    
    // ========================================================================
    // Legacy v1.x EHSS helper functions
    // ========================================================================
    
    /**
     * @brief Rotate molecule randomly and compute max impact parameter
     * 
     * Randomly rotates the molecule geometry and computes the maximum impact
     * parameter b_max by projecting all atoms onto the plane perpendicular
     * to the collision axis.
     * 
     * @param atom_centers Atom positions in molecule frame [m]
     * @param atom_radii Atomic radii [m]
     * @param collision_axis Direction of relative velocity (unit vector)
     * @param ion_radius Ion hard-sphere radius [m]
     * @param sigma_eff_m2 Optional effective cross-section [m²] for b_max expansion
     * @param rng Random number generator
     * @return Rotated molecule with b_max
     */
    static RotatedMolecule rotate_and_analyze_molecule(
        const std::vector<Vec3>& atom_centers,
        const std::vector<double>& atom_radii,
        const Vec3& collision_axis,
        double ion_radius,
        double sigma_eff_m2,
        PhysicsRng& rng
    );

    static RotatedMolecule rotate_and_analyze_molecule(
        const std::vector<Vec3>& atom_centers,
        const std::vector<double>& atom_radii,
        const Vec3& collision_axis,
        double ion_radius,
        double sigma_eff_m2,
        const double rotation[3][3]
    );
    
    /**
     * @brief Sample impact geometry (tangent basis + neutral offset)
     * 
     * Constructs orthonormal tangent basis and samples random impact parameter.
     * 
     * @param collision_axis Direction of relative velocity (unit vector)
     * @param b_max Maximum impact parameter [m]
     * @param rng Random number generator
     * @return Impact geometry
     */
    static ImpactGeometry sample_impact_geometry(
        const Vec3& collision_axis,
        double b_max,
        PhysicsRng& rng
    );
    
    /**
     * @brief Detect collision with rotated atoms
     * 
     * Checks if the ion collides with any atom in the rotated molecule.
     * If collision occurs, computes the contact normal.
     * 
     * @param rotated_atoms Rotated atom positions [m]
     * @param atom_radii Atomic radii [m]
     * @param neutral_offset Neutral molecule offset in impact plane [m]
     * @param collision_axis Direction of relative velocity (unit vector)
     * @param ion_radius Ion hard-sphere radius [m]
     * @return Collision result (hit flag + contact normal)
     */
    static CollisionResult detect_atom_collision(
        const std::vector<Vec3>& rotated_atoms,
        const std::vector<double>& atom_radii,
        const Vec3& neutral_offset,
        const Vec3& collision_axis,
        double ion_radius
    );
    
    /**
     * @brief Compute specular reflection velocity
     * 
     * Reflects relative velocity off contact normal: v' = v - 2(v·n)n
     * 
     * @param relative_velocity Relative velocity before collision [m/s]
     * @param contact_normal Normal vector at contact point (unit vector)
     * @return Reflected relative velocity [m/s]
     */
    static Vec3 compute_reflected_velocity(
        const Vec3& relative_velocity,
        const Vec3& contact_normal
    );
    
    /**
     * @brief Transform reflected relative velocity back to lab frame
     * 
     * Computes COM velocity and adds reflected relative velocity.
     * 
     * @param v_rel_reflected Reflected relative velocity [m/s] (COM frame)
     * @param v_ion_lab Ion velocity before collision [m/s] (lab frame)
     * @param v_neutral_lab Neutral velocity [m/s] (lab frame)
     * @param ion_mass Ion mass [kg]
     * @param neutral_mass Neutral mass [kg]
     * @return Ion velocity after collision [m/s] (lab frame)
     */
    static Vec3 to_lab_frame(
        const Vec3& v_rel_reflected,
        const Vec3& v_ion_lab,
        const Vec3& v_neutral_lab,
        double ion_mass,
        double neutral_mass
    );
    
    /**
     * @brief Sample random isotropic direction on unit sphere
     * 
     * Uses spherical coordinates with uniform sampling:
     * cosθ ~ U(-1,1), φ ~ U(0,2π)
     * 
     * @param rng Random number generator
     * @return Unit vector with isotropic distribution
     */
    static Vec3 sample_isotropic_direction(PhysicsRng& rng);
};

} // namespace ICARION::physics::collision_core
