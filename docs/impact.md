# High-velocity impact host

`vumat_pd_impact` runs explicit correspondence-PD impact problems with several
bodies, each driven by its own VUMAT plugin. It reuses the library's material
coupling (`VumatPdCorrespondenceMaterial`: corotational kinematics, block VUMAT
calls, history storage) and adds the parts the tensile host does not have:

| Feature | Implementation |
|---|---|
| Several bodies | Separate neighbourhoods per body. No bonds cross bodies. |
| Initial conditions | Uniform initial velocity per body |
| Constraints | Node sets read from file, `ux = uy = uz = 0` |
| Contact | Short-range repulsive penalty between nodes of different bodies, and between nodes of the same body that were not reference neighbours (fragments). Reference neighbours never contact, even after their bond breaks: a compressed pair whose bond breaks would otherwise behave like a pre-loaded spring being released and inject energy. Force density `c (r_c - r)/delta V_j`, `c = C_c 18 K_c/(pi delta^4)` |
| Zero-energy control | `bond_based`: `C_hg 18K/(pi delta^4) ((2Y - (F_i+F_j) xi) . e) / |xi|` along the deformed bond. `state_based`: `C_hg 18K/(pi delta^5) (2Y - (F_i+F_j) xi)`. |
| Shock capturing | Artificial bulk viscosity `q = rho l (Q1 l trD^2 - Q2 c trD)` for `trD < 0`, added to the Cauchy stress |
| Fracture | A bond breaks when an end node has failed in the VUMAT (state flag) and the bond stretch exceeds `bond_failure_stretch`, or when any bond exceeds `bond_max_stretch`. `K_i` and `F_i` are rebuilt from intact bonds. Nodes with fewer than `min_intact_bonds` intact bonds, with `det(K) / (tr K / 3)^3` below `shape_tensor_tolerance` (default 1e-6), or with `J` outside (0.05, 20) are detached: they carry no stress and interact through contact only. The generator uses `min_intact_bonds = 12` (about 10 % of a full family at `delta = 3.015 dx`). With 6, sparse families near the plug produced spurious point speeds above 3 km/s and a 12 % energy error in the coarse 1650 m/s case. |
| Output | `history.csv` with velocity, momentum, kinetic, internal and plastic energy per body, rear-surface centre displacement, failed/detached counts, broken-bond fraction, mechanism energies and the energy balance. Legacy binary VTK fields for ParaView. |

Units are SI (m, kg, s, Pa, K). The tensile host keeps its mm-ms-N-MPa contract.

## Relation to Peridigm and CabanaPD

The non-material parts follow the established open-source PD codes, so a run can be set up and checked the same way:

| Item | Here | Peridigm | CabanaPD |
|---|---|---|---|
| Contact force | `C_c 18K/(pi delta^4) (r_c - r)/delta V_j`, `C_c = 15`, `r_c = 0.9 dx` | `Short Range Force`, `c = 18k/(pi delta^4)` with a user spring constant | `NormalRepulsionModel`, same form, `15 c`, `contact_horizon_factor 0.9` |
| Contact pairs | different bodies, and same-body nodes that were not reference neighbours | excludes all bonded (reference-family) nodes, broken or not | all pairs within `r_c` |
| Zero-energy control | `stabilization: bond_based` or `state_based` | `Stabilizaton Type: Bond Based` (identical force) or `State Based` (Silling 2017, identical force) | — (bond-based models) |
| Bond damage in the correspondence kinematics | `K_i`, `F_i` rebuilt from intact bonds | `(1 - bondDamage)` weights in `K_i`, `F_i` | — |
| Critical time step | Silling-Askari, `dt_safety_factor` | Silling-Askari, `Safety Factor` (0.7 typical) | Silling-Askari, `timestep_safety_factor` (0.7) |

Neither reference code has an EOS, artificial bulk viscosity or a VUMAT-driven failure flag. Those follow hydrocode practice: LS-DYNA-style `Q1`/`Q2` and IEROD=3.

**Time step.** The Silling–Askari estimate is derived for bond-based (PMB) stiffness. It does not account for correspondence stresses under shock compression, hourglass forces or the 15x contact stiffness. For the 1650 m/s sphere-on-plate case:

- `dt_safety_factor = 0.7`, the Peridigm/CabanaPD default, diverged.
- `0.25` was stable, with the energy balance within 2 %.

The generator uses 0.25.

**Stabilisation sensitivity.** In the coarse 1650 m/s case (dx = 0.635 mm, five nodes across the sphere radius), the residual projectile speed depends strongly on the stabilisation choice:

| Stabilisation | Residual speed | Note |
|---|---|---|
| bond-based, C = 0.05 | 761 m/s | |
| bond-based, C = 0.02 | 876 m/s | |
| state-based, C = 0.05 | 513 m/s | |
| state-based, C = 0.02 | 729 m/s | |
| none | — | diverged (zero-energy modes) |

Hourglass work was 14–33 % of the impact energy. Results at this resolution are not discretisation-independent. Report `hourglass_J` and check that the spread shrinks with refinement before comparing with other solvers.

## Build and run

```sh
cmake --preset release
cmake --build --preset release
python examples/impact/make_impact_inputs.py --out runs/coarse --dx 0.635e-3
./build/release/bin/vumat_pd_impact runs/coarse/case.json
```

Options: `--max-steps N`, `--t-end s`, `--output dir`, `--field-interval s`
(`0` disables fields), `--history-interval s`. The time step is either a fixed
`time.dt`, or `time.dt_safety_factor` times the Silling–Askari critical step.
The generator uses a factor of 0.25 (see below).

## Case file (`vumat-pd-impact-1`)

```text
schema, name, units ("SI"), output_directory
pd:   dx, horizon, stabilization (bond_based | state_based), hourglass_coefficient,
      bulk_viscosity_q1, bulk_viscosity_q2,
      bond_failure_stretch, bond_max_stretch, min_intact_bonds, shape_tensor_tolerance (optional),
      contact_radius, contact_coefficient, contact_bulk_modulus
time: t_end, dt | dt_safety_factor, history_interval, field_interval
bodies[]: name, nodes (csv: id,x,y,z,volume[,mass]), fixed_set, rear_set,
          initial_velocity, bulk_modulus, sound_speed,
          material { plugin, nstatev, density, reference_temperature, props,
                     state_index { eqps, temperature, damage, failed, pressure, mises } }
```

Node sets are comma-separated node ids. `state_index` values are 1-based
(Fortran) positions in the state vector. Paths are relative to the case file,
and plugins are resolved from the executable directory.

## Impact material plugin (`materials/impact/JcEosImpact.f90`)

`props(1)` selects the model.

**Model 1: Johnson–Cook strength, Mie–Grüneisen EOS and Johnson–Cook damage**

```text
 2 G   3 K (info)  4 A  5 B  6 C  7 n  8 m  9 rate0  10 Tref  11 Tmelt
12 rho0  13 beta_heat  14 Cp  15 C0  16 S1  17 S2  18 S3  19 Gamma0  20 a
21-25 D1..D5  26 pmin intact  27 pmin failed  28 efmin  29 damage on/off
```

- **Rate:** the effective total strain rate `sqrt(2/3 d:d)`, the analogue of LS-DYNA MAT015 `VP=0`. `rate/rate0` is clipped at 1 or above.
- **Deviatoric response:** radial return on the deviatoric stress. The yield stress uses the temperature at the start of the step. There is no yield-history floor.
- **Heating:** `dT = beta * sigma_y * d_ep / (rho * Cp)` with the current density.
- **Pressure:** Mie–Grüneisen in the LS-DYNA form, with `mu = 1/J_eos - 1`. The total specific internal energy is integrated with the trapezoidal rule, solved in closed form for `p_new`. Pressure is cut at `pmin`.
- **Damage:** `D += d_ep / eps_f`, with `eps_f = (D1 + D2 exp(D3 eta))(1 + D4 ln rate*)(1 + D5 T*)` and `eta = sigma_mean / q` (tension positive). Convert `D3` if a source uses compression-positive triaxiality.
- **Failure:** at `D >= 1` the node fails. The deviatoric stress is set to zero, and the EOS pressure is kept with the cutoff `pmin failed`. This mirrors LS-DYNA `IEROD = 3`.

**Model 2: bilinear isotropic J2 (LS-DYNA MAT_003, BETA = 1)**

```text
2 G  3 K  4 sigma_y  5 Hp (plastic-strain hardening)  12 rho0
15-20 C0 S1 S2 S3 Gamma0 a  (optional Mie-Gruneisen EOS, LS-DYNA *EOS_GRUNEISEN)
```

With `C0 > 0` the pressure follows the same Mie-Gruneisen update as model 1, with no tension cutoff (MAT_003 has none). With `C0 = 0` it is `p = -K ln J`.
The example generator sets the 440C values `C0 = 4580 m/s, S1 = 1.48, Gamma0 = 1.93`. If you are given a total-strain tangent `Et`, use `Hp = E Et / (E - Et)`.

**State:** 1 init, 2 eqps, 3 T, 4 damage, 5 failed (2 means an inverted point), 6 e (J/kg), 7 p, 8 eta, 9 rate, 10 q, 11 J_eos.

The EOS uses `J_eos`, the volume ratio integrated from the strain increments (`J_eos *= exp(tr d_eps)`), not `det(F)`. When the host re-references `F` after bond loss, the strain increment is zero, so the pressure cannot change without compression work. In an early version, using `det(F)` for the EOS let failed nodes gain GPa pressures with no energy and drive the energy balance unstable.

`defgradNew` is an input, as in the Abaqus VUMAT contract. The adapter supplies it from the PD deformation gradient.

## Verification in CTest

`jc_eos_impact_material_point` (`tests/jc_eos_impact_test.py`) checks the plugin
against independent Python calculations:

- The first non-zero increment is integrated.
- Isentropic compression to J = 0.85 matches an RK4 integration of `de/dJ = -p/rho0` in pressure and energy (agreement to 5 significant digits).
- The flow stress stays on the JC surface at the prescribed total strain rate.
- Adiabatic heating equals `beta Wp / Cp`, and the material softens thermally.
- Failure occurs in shear. After failure `s = 0`, the EOS pressure is kept in compression, and there is no tension.
- Bilinear hardening of the projectile model.
- The optional projectile Mie-Gruneisen EOS matches the reference pressure in compression and tension, with no tension cutoff.

`impact_smoke` runs a small sphere-on-plate case (2 mm sphere, 500 m/s,
1.5 µs) and checks termination, finite output, the deceleration of the
projectile and the energy balance (within 5 %).

Energy balance in the smoke case:

- Without damage, the balance error is about 0.1 %.
- With bond breakage it is a few per cent. Energy stored in a bond is released when the bond breaks, and that energy is not tracked.
- When a node loses bonds, the jump in `F_i` caused by rebuilding `K_i` is treated as re-referencing, not deformation. Without this, the jump produced spurious strain and viscous work (+100 % energy error).

## Known limitations

- **Not validated against a matching experiment.** The example parameters are a literature candidate set for 6061-T6 and 440C. The generator records the provenance of every value in `parameters.json`.
- **Hourglass energy.** The hourglass energy can be a large share of the internal energy at coarse resolution (about 20–50 % in the smoke case). Report `hourglass_J` and study `hourglass_coefficient` with refinement.
- **Contact and bond-failure settings.** The contact and bond-failure parameters are numerical choices. They have no one-to-one counterpart in SPH contact options.
- **Thermal pressure in confined shear.** With `Gamma0 > 0`, heating at fixed volume raises the pressure and lowers `eta`, which delays JC failure. This is the expected coupling, but it matters in material-point comparisons.

## Known issues in `materials/examples/JohnsonCook.f90`

The tensile-benchmark plugin is unchanged so that the archived paper results
still reproduce. It should not be used for impact. Its known issues:

- The yield stress depends on the plastic strain rate `epInc/dt`, not the total strain rate.
- `yield = max(yield, oldYield)` stops thermal and rate softening.
- In the internal-energy increment `0.5 (sigma_old + sigma_new) : d_eps`, the shear terms are counted once instead of twice.
- The plastic work is taken as `0.5 d_ep q_new`, not `sigma_y d_ep`.
- The first increment after initialisation returns the elastic trial stress and skips the energy update.
- There is no EOS and no damage.

`JcEosImpact.f90` addresses all of these.
