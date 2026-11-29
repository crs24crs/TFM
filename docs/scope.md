# Scope and roadmap — TFM

**Title:** Kinetic modeling of plasma instabilities in a Hall thruster discharge
**Author:** Carlos Rodríguez Sánchez · **Supervisor and tutor:** Alberto Marín Cebrián (UC3M)
**Deliverable:** report in LaTeX (UC3M template, same format as Carlos's bachelor thesis), English, ≤ 60 pages
excluding TOC and appendices. Defense: June 2027.
Rewritten 2026-11-29 after the scoping session. Replaces the previous P0–P5 roadmap.

## Motivation
- Hall effect thrusters (HETs) are the dominant electric propulsion technology, especially since large
  constellations such as Starlink.
- Open problem: **anomalous electron cross-field transport**. Electrons emitted by the cathode should be confined by the
  radial magnetic field and reach the anode only through rare collisions with neutrals, but the measured electron
  current to the anode is far larger than collisions can explain.
- Proposed cause: plasma **oscillations**. MHz-range azimuthal oscillations driven by the **electron cyclotron drift
  instability (ECDI)** are considered the main contributor.
- Terminology: "oscillations", "instability-driven transport", "anomalous transport". Never "turbulence", even
  though several papers use it.

## Goal
Build a 1D kinetic (PIC) simulation of the ECDI step by step, starting from the tutor's prototype. Validate a baseline
against Bello-Benítez et al. (2025). Then vary the numerical model (e.g. momentum- vs energy-conserving PIC) and the
numerical parameters (particles per cell, cell size, time step), and later the physical regime (supersonic electron
drift). The question throughout: which models and parameters reproduce the instability-driven transport well, and
which do not?

## Model
- **Kinetic, particle-in-cell (PIC), explicit, electrostatic.** Resolves the velocity distribution of each species.
  It is more expensive than a fluid model.
- **Collisionless and idealised:** no neutrals, ionisation, collisions, walls, particle injection or velocity
  refreshing ("virtual axial length"). All electron transport is instability-driven.
- **1D3V, periodic:** one position coordinate $x$ (azimuthal, a closed loop around the channel) and three velocity
  components $(v_x, v_y, v_z)$.
- **Axes.** Our labels follow the tutor's prototype ($x$ = simulated coordinate), so they differ from Bello's:

| Direction | Ours | Bello et al. | Role |
|---|---|---|---|
| Azimuthal | $x$ | $y$ | Simulated, periodic; direction of the $\mathbf E_0\times\mathbf B_0$ drift |
| Axial | $y$ | $z$ | Direction of $\mathbf E_0$ (not resolved) |
| Radial | $z$ | $x$ | Direction of $\mathbf B_0$ (not resolved) |

- **Electrons** feel $\mathbf E_0 = E_0\mathbf 1_y$, $\mathbf B_0 = B_0\mathbf 1_z$ and the self-consistent field
  $E_1\mathbf 1_x$. Initial state: a drifting Maxwellian with $u_{xe0} = E_0/B_0$.
- **Ions** are cold and unmagnetized, and feel only $E_1\mathbf 1_x$. They do not feel $E_0$: this keeps the initial
  state a homogeneous equilibrium (Bello §III-A).
- $E_1$ comes from charge separation ($n_i \ne n_e$) through Poisson's equation.
- **Anomalous-transport diagnostic:** the axial electron current $\langle j_{ye}\rangle$.
- **Energy is not conserved by the physics.** $E_0$ does work once electrons move axially:
  $d\mathcal E/dt = E_0\langle j_{ye}\rangle L$ per unit transverse area (Bello Eq. 13, in our axes).

## Reference case: Bello et al. (2025), Table I (hydrogen)
**Fundamental:** $m_i$ = proton mass (Table I says "1 u", but the derived values below only match with
$m_p = 1.6726\times10^{-27}$ kg), $E_0 = 10^4$ V/m, $B_0 = 200$ G $= 0.02$ T, $n_0 = 10^{17}$ m⁻³, $T_{e0} = 6$ eV.
Bello's ion axial velocity $u_{zi0} = 2.5$ km/s is along our $y$ and has no effect in 1D.

**Numerical:** $L = 12\pi\ell_{e0} = 5.359$ mm, 100 cells ($\Delta x = 53.59$ µm), $N_{ppc} = 200$,
$\Delta t = 5\times10^{-12}$ s, $N_t = 6\times10^5$ (3 µs). The linear phase lasts ≲ 0.2 µs ≈ $4\times10^4$ steps.

**Derived** (verified 2026-11-29). Bello's frequencies are $\omega/2\pi$:

| Quantity | Value |
|---|---|
| $u_{xe0}$ | 500 km/s |
| $c_{e0}$ | 1027 km/s |
| $c_{s0}$ | 23.97 km/s |
| $M_e = u_{xe0}/c_{e0}$ | 0.487 (subsonic) |
| $\lambda_{D0}$ | 57.58 µm |
| $\ell_{e0}$ | 142.1 µm |
| $\rho_{e0}$ | 292.0 µm |
| $\omega_{pe0}/2\pi$ | 2.839 GHz |
| $\omega_{ce}/2\pi$ | 0.560 GHz |
| $\omega_{pi0}/2\pi$ | 66.26 MHz |
| $\omega_{lh}/2\pi = \sqrt{\omega_{ce}\omega_{ci}}/2\pi$ | 13.07 MHz |

**Resolution:** $\Delta x/\lambda_{D0} = 0.93$, $\omega_{pe0}\Delta t = 0.089$, $\omega_{ce}\Delta t = 0.018$,
$c_{e0}\Delta t/\Delta x = 0.096$.

**Linear-theory targets** (Bello §II, wavevector along $x$ only, $L$ as above; $k_x = 2\pi n_\lambda/L$):
- $n_\lambda = 13$ ($m = 2$ band), the fastest growing: $\gamma/2\pi = 34.7\times10^6$ s⁻¹,
  $k_x\ell_{e0} = 2.167$, $\omega_r/2\pi = 46.6$ MHz.
- $n_\lambda = 7$ ($m = 1$ band): $\gamma/2\pi = 32.6\times10^6$ s⁻¹, $k_x\ell_{e0} = 1.167$,
  $\omega_r/2\pi = 27.1$ MHz.
- Bello's own 2D PIC run (0–0.2 µs): dominant mode $n_\lambda = 7$ with $\omega_r/2\pi = 55.6$ MHz, which is higher
  than linear theory. Phase speed 42.6 km/s.

**Caveats to keep in mind**
1. Bello's model is 2D (axial-azimuthal); ours is 1D. Their linear theory (Fig. 1) is purely azimuthal, so the linear
   phase is comparable. Long-term behaviour may differ. For 1D long-term behaviour, compare with the 1D literature:
   Janhunen 2018, Lafleur 2016, Tavassoli 2023, Sharma 2025.
2. Noise: Bello's spectra effectively average over 50 axial cells. 1D at $N_{ppc} = 200$ is noisier per mode and may
   need more particles per cell.
3. Hydrogen ions at 200 G: Sharma 2025 estimates $\rho_i \approx 1.3$ mm and an ion gyroperiod of about 3.3 µs.
   Treating ions as unmagnetized is fine in the linear phase but questionable at late times.

## Roadmap
Tasks come from the tutor one at a time, each after the previous one is done. This table is the expected path:
update it as tasks arrive.

Every task ends with:
1. A check script whose printed numbers match their expected values.
2. A half-page note for the tutor (`docs/notes/T<k>.md`).
3. Decisions and notation logged.
4. Carlos commits.

| # | Task | Done when | Status |
|---|---|---|---|
| T0 | Understand the tutor's prototype `prototypes/conservation_test.py` (annotated walkthrough). Carlos runs it and changes one parameter himself | Carlos can explain every function, the grid, the Poisson gauge and the diagnostics; walkthrough saved in `docs/` | **current** |
| T1 | Boris pusher, single particle, standalone script (Hockney & Eastwood §4-7-1, Eqs. 4-96 to 4-103) | Gyration frequency follows $\tan(\omega\Delta t/2) = \Omega\Delta t/2$ (Eq. 4-94); $\lvert\mathbf v\rvert$ is conserved in pure $B$; orbit radius follows Eq. 4-95; guiding centre drifts at $E_0/B_0$ | next |
| T2 | Extend the prototype to 1D3V with Boris: 3 velocity components, $B_0$ and $E_0$ on electrons, Bello parameters, drifting Maxwellian electrons, cold ions | Runs; the initial equilibrium holds until the instability grows; diagnostics $E_1(x,t)$, energies, $j_{ye}$ | |
| T3 | Linear theory: understand and solve the ECDI dispersion relation (Bello Eqs. 1–6) for wavevectors along $x$ | Reproduces Bello Fig. 1 and the targets above | |
| T4 | Validate the linear phase: growth rates and frequencies from PIC (FFT of $E_1$) vs T3 and Bello | Agreement within the tolerance agreed with the tutor (O-4) | |
| T5+ | Studies, in the order set by the tutor: (a) numerical parameters $N_{ppc}$, $\Delta x$, $\Delta t$ and conservation; (b) momentum- vs energy-conserving PIC and other algorithms; (c) 1D vs 2D discussion against the 1D literature; (d) supersonic drift $M_e > 1$, theory first | Defined when assigned | |
| W | Report writing: continuous, chapters drafted as tasks finish | June 2027 | |

Indicative timeline (adjust with the tutor):

| Period | Tasks |
|---|---|
| Dec 2026 | T0–T1 |
| Jan 2027 | T2 |
| Feb–Mar 2027 | T3–T4 |
| Mar–May 2027 | T5+ |
| May–Jun 2027 | Final writing |

## Sources (in project knowledge)
- Bello-Benítez, Marín-Cebrián & Ahedo, Phys. Plasmas 32, 012307 (2025): the main reference (`bell25.pdf`; preprint
  `bello_article_ECDI_pop.pdf`). Their code PICASO is 2D, explicit, momentum-conserving, with Boris and an FFT Poisson
  solver.
- Hockney & Eastwood, *Computer Simulation Using Particles*, §4-7-1, pp. 111–113 (`boris.pdf`): the Boris integrator.
- Birdsall & Langdon, *Plasma Physics via Computer Simulation*: general PIC reference (not uploaded).
- `powi23.pdf`: accuracy of explicit energy-conserving vs momentum-conserving PIC for under-resolved simulations.
- Sharma, Smolyakov & Spiteri, Phys. Plasmas 32, 062303 (2025): long-term 1D3V ECDI simulations (xenon).
- `tavassoli2023.pdf`, `janhunen2018.pdf`, `Lafleur2016.pdf`: 1D-azimuthal ECDI literature. `charoy.pdf`: 2D
  axial-azimuthal PIC benchmark.
- Claims without one of these sources are marked [CITE] until one is found.
