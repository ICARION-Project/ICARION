# Discontinuous field waveforms and CPU RK4

A step that straddles a voltage switch can evaluate forces on both sides of the
jump. ICARION therefore divides supported RK4 intervals at recognized switching
times, rather than relying on a smaller timestep alone to select the correct
side. Smooth waveforms continue to use the actual RK stage time.

## Recognized switches

The event schedule covers FieldArray terms with `scale_type: "TWIMS"` and
`twims_waveform: "asymmetric_square"`. Frequency, phase, electrode-position
phase shift and duty cycle come from the term configuration. There is no fixed
benchmark frequency, number of phases or instrument size in this schedule.
Duty 0 or 1 has no periodic switches; zero amplitude also has no voltage jump.

This path requires one domain, CPU RK4, all ion birth times equal to zero,
no space charge and no reactions. Recognized switching terms combined with
GPU, RK45, multiple domains or nonzero birth schedules are rejected before
propagation. Smooth sinusoidal terms do not require this switching schedule.

Waveform-library `pwm`, `pulsed` and step-interpolated `arbitrary` functions are
not enumerated by this interface. They retain stage-sampled evaluation.
The event-aware accuracy described here must not be assumed for them.
See [Waveform definitions](fields-waveforms.md#waveform-definitions).

## Values on either side of a switch

Each periodic edge has a cycle number and a rising/falling identity. The clock
uses long-double intermediate arithmetic to calculate one timestamp in the
simulation's double-precision representation. Edges with equal timestamps
are grouped; neighboring representable timestamps remain separate. If the
distinct edges of one wave cannot be represented separately, the calculation
fails explicitly. No absolute-time tolerance merges them.

Ordinary evaluation of the recognized square wave is right-continuous. During
integration, the accepted interval ends at the next transition. The final RK4
stage uses the left-hand value, and the next interval starts with the right-hand
value. For example, an interval ending at a high-to-low transition uses the
high value at its final stage; the following interval begins with the low value.

Within that interval, each discontinuous coefficient keeps its explicitly
selected value. Smooth coefficients and RF use the actual RK4 stage time.
This prevents rounding of a stage time onto a neighboring timestamp from
selecting the wrong side. Boundary refinement retains the same interval
endpoint time.

## Timesteps, collisions and boundaries

RK4 normally uses `simulation.dt_s`. A switch can shorten an accepted interval
without permanently reducing the requested base timestep. The final simulation
step is also shortened to reach `total_time_s`. RK45 remains adaptive for its
supported smooth-field configurations, but is excluded from this switching
path. Global output sample time and individual ion time are distinct quantities;
see [Output files](output-files.md).

Each accepted elapsed interval, including a shortened step or supported localized
contact, is supplied to the existing collision subcycles. Rejected geometry
trials do not generate collision intervals. This preserves the existing
collision law; it does not establish a higher-order coupling of stochastic
collisions to the time-dependent force.

Domain loss, numerical field-domain absorption and supported analytical contact
remain separate operations. Field data failures still propagate as errors
unless an explicitly selected and supported Cartesian `absorb` policy applies.
Recognized switches do not fill invalid fields, supply arbitrary CAD contact
or relax native final-segment support checks. See [Boundary conditions](boundary-conditions.md).

## Numerical and physical validation

The existing waveform tests compare piecewise analytical motion, different
phases and duty cycles, nearby representable switching times, smooth RF,
contact handling and restoration after failed steps. These checks address the
numerical method. They do not establish spatial FD accuracy or quantitative
convergence of driven stochastic TWIMS transport.

For a particular instrument, check mesh or map resolution, timestep, collision
resolution and sampling uncertainty for the observables of interest. Agreement
in median arrival time or active fraction does not establish agreement in
mean energy. See [Validation](validation.md).

For C++ callers, `RK4Strategy` advances one interval. Callers outside the
simulation engine must divide recognized switching intervals using the field
model's transition schedule and interval view. Rebuilding C++ clients is
required when using the corresponding interfaces; the FieldArray format and
JSON switch configuration are unchanged.
