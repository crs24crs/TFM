# Decisions log — TFM

A short record of choices that later work must respect.

**Entry format:** **ID · date · decision.** Why · consequences. Newest entries go at the bottom of each section.

**Sections:**
- **S**: scope
- **W**: way of working
- **D**: settled numerics
- **A**: assumed, pending the tutor's confirmation
- **O**: open

Claude: read this before changing anything. Propose new entries; never deviate silently.

Rewritten 2026-11-29 after the scoping session. IDs from the previous version are retired.

## Scope (S)

**S-1 · 2026-11-29 · 1D3V, periodic, coordinate $x$.** The simulated coordinate is $x$, as in the tutor's prototype,
everywhere: code, report and defense. It is the azimuthal direction, a closed loop around the channel. There are three
velocity components. No 2D extension is planned.

**S-2 · 2026-11-29 · Axes relabelled with respect to Bello.**
- Ours: $x$ azimuthal, $y$ axial, $z$ radial. Bello's: $y$ azimuthal, $z$ axial, $x$ radial.
- So $\mathbf E_0 = E_0\mathbf 1_y$ and $\mathbf B_0 = B_0\mathbf 1_z$, giving a drift $u_{xe0} = E_0/B_0$ along $+\mathbf 1_x$.
- Electrons feel $E_0\mathbf 1_y + E_1\mathbf 1_x$ and $B_0\mathbf 1_z$. Ions feel only $E_1\mathbf 1_x$.
- Why: S-1 forces $x$ to be the drift direction, and this choice keeps a right-handed set with a positive drift.
- Consequence: every quantity quoted from Bello must be translated (see `notation.md`).

**S-3 · 2026-11-29 · Collisionless, idealised scenario.** No neutrals, ionisation, collisions, walls, particle
injection or velocity refreshing ("virtual axial length"). All electron transport is instability-driven. Bello §IV
(injection) is out of scope unless Carlos decides otherwise.

**S-4 · 2026-11-29 · Ions are cold, unmagnetized and do not feel $E_0$.** Why: as in Bello §III-A, this keeps the
initial state a homogeneous equilibrium. Caveat: for hydrogen at 200 G the ion gyroperiod is ≈ 3.3 µs (Sharma 2025),
so this is only safe at early times.

**S-5 · 2026-11-29 · Validation: Bello Table I parameters, linear phase.** Compare growth rates and frequencies of the
unstable modes with the dispersion relation (Bello Eq. 4, wavevector along $x$) and with Bello's §II and §III-B numbers.
Status: "probably", pending the tutor's confirmation (A-1).

**S-6 · 2026-11-29 · Supersonic is relative to the electron thermal speed.** $M_e = u_{xe0}/c_{e0}$,
$c_{e0} = \sqrt{T_{e0}/m_e}$. The reference case has $M_e = 0.49$. The supersonic study comes last, with theory before
simulation.

**S-7 · 2026-11-29 · Task-by-task development.** The tutor assigns the next task when the previous one is done. The
roadmap in `scope.md` is the expected path and is updated as tasks arrive.

**S-8 · 2026-11-29 · Terminology:** "oscillations", "instability-driven/anomalous transport". Never "turbulence".

**S-9 · 2026-11-29 · Language:** English for code, comments, docs, report and defense.

**S-10 · 2026-11-29 · Report:** LaTeX, UC3M template as in Carlos's bachelor thesis (`memoria.tex`), ≤ 60 pages
excluding TOC and appendices, defense June 2027.

## Way of working (W)

**W-1 · 2026-11-29 · The tutor's prototype is the template.** Follow the structure and names of
`prototypes/conservation_test.py`. Do not modify that file: copy it into the task folder and extend the copy.

**W-2 · 2026-11-29 · Human-readable code.**
- Explicit loops, one step per line, comments in physics terms.
- Any Python feature is allowed if it is explained the first time.
- When there is a choice, take the version that is easier to understand and debug over the efficient or elegant one.

**W-3 · 2026-11-29 · Per-task check scripts, no test framework yet.** Each task has scripts that print checked numbers
next to their expected values, and plot. `src/` and pytest are introduced, and taught, only when a script gets too
complicated.

**W-4 · 2026-11-29 · No numba for now.** The prototype imports it but does not use it; keep it that way until a run is
too slow (O-8).

**W-5 · 2026-11-29 · Division of work between Carlos and Claude.**
- Claude Code may write the code, but for every physics kernel it first shows the equations and then maps each code line
  to them. Carlos may then modify the kernel.
- Claude Code uses the Learning output style (it leaves `TODO(human)` for pieces worth writing by hand) and plan mode.
  Edits are approved one by one.
- Carlos commits. Claude never commits or pushes.

**W-6 · 2026-11-29 · Every task ends with a half-page note for the tutor** (`docs/notes/T<k>.md`): what was done,
plots, open questions. These notes are raw material for the report.

## Numerics: settled (D), as implemented in the tutor's prototype

**D-1 · 2026-11-29 · Stack:** Python 3 + NumPy/SciPy, matplotlib, tqdm.

**D-2 · 2026-11-29 · SI units.** Temperatures are stored in J and reported in eV. Angular frequencies are in rad/s;
when quoting $f = \omega/2\pi$, label it.

**D-3 · 2026-11-29 · Periodic grid of `nx` nodes.** Node `nx-1` duplicates node 0; the number of cells is `nx-1`. On
deposition, the density on the last node is folded onto node 0.

**D-4 · 2026-11-29 · Positions in cell units.** `pos = (x - xmin)/dx`, wrapped with `% (nx-1)`.

**D-5 · 2026-11-29 · Weights:** equal and constant, `w = n*dx/Nppc`, with the same `Np` for both species. This gives
discrete zero net charge, which D-7 relies on.

**D-6 · 2026-11-29 · Charge deposition:** CIC (linear) to nodes.

**D-7 · 2026-11-29 · Poisson solver.**
- Method: 2nd-order finite differences with a direct sparse solve (`spsolve`).
- Gauge: the last matrix row is replaced by $\phi$[`nx-1`] $= 0$.
- Correct only if the net charge is zero (D-5). Flag anything that breaks it.

**D-8 · 2026-11-29 · Two explicit movers in the prototype.**
- `move_particlesMC`: $E$ at nodes, CIC interpolation. Momentum-conserving.
- `move_particlesEC`: $E$ at cell centres, NGP interpolation. Energy-conserving.
- `move_particlesMC2`: experimental.
- All are kept and must stay selectable. They seed the later MC vs EC comparison.

**D-9 · 2026-11-29 · Particle loading:** uniform random positions, Maxwellian velocities by inverse-CDF sampling
(`erfinv`).

**D-10 · 2026-11-29 · Reference ion mass = proton mass**, $1.67262192\times10^{-27}$ kg. Why: Bello's Table I says
"1 u", but its derived values ($c_{s0} = 23.97$ km/s, $\omega_{pi0}/2\pi = 66.26$ MHz) only match the proton mass.
With 1 u they are 0.4% off.

**D-11 · 2026-11-29 · Repository** at `C:\Users\crs24\GitHub\TFM\TFM`, not in OneDrive. Papers and outputs are not
committed.

**D-12 · 2026-11-30 · T0 output version.** tasks/T0_prototype/conservation_test_v2.py is the working copy of the tutor's
prototype (physics unchanged): mover chosen by a variable, np.random.seed(seed), CFL warning with |v|, numba import
removed, labelled console output and figures in outputs/T0/. Momentum change is normalised by sqrt(Np)*mi*vti*w
instead of P(0). Closes O-7 (seed).

## Assumed, pending the tutor (A)

**A-1 · Validation case = Bello Table I, linear phase (S-5).** Alternative: the 1D xenon benchmark of Tavassoli 2023
and Sharma 2025. *Carlos asks the tutor (T1).*

**A-2 · Baseline scheme: energy-conserving (EC) or momentum-conserving (MC)?** Carlos expects EC first. Bello's code
PICASO is MC, so an EC baseline is a deliberate difference to discuss in the validation. *Carlos asks the tutor (T2).*
The Boris task (T1) does not depend on this choice.

## Open questions (O)

**O-1 · Boris initialisation (decide in T1/T2).** Leapfrog/Boris velocities live at $t^{n-1/2}$; the prototype starts
them at $t^0$. Should velocities be pushed back half a step at start? And kinetic energy should be time-centred,
$\tfrac12(K^{n-1/2}+K^{n+1/2})$, before judging energy conservation.

**O-2 · Storage of 3 velocity components (decide in T2).** Three separate arrays (`vx_e`, `vy_e`, `vz_e`) or one
`(Np, 3)` array?

**O-3 · What "conservation study" means (tutor, T3).** Options: (a) closed box without external fields, where total
energy must stay constant (the prototype's setup); (b) the ECDI run, measuring the residual of
$d\mathcal E/dt = E_0\langle j_{ye}\rangle L$; (c) both.

**O-4 · Validation tolerance** in $\gamma$ and $\omega_r$, and how $\gamma$ is measured (e.g. a fit of
$\ln\lvert\hat E_1(k_x,t)\rvert$ in the linear window). Decide with the tutor before T4.

**O-5 · Supersonic case:** which parameter is varied to reach $M_e > 1$ ($E_0$, $B_0$ or $T_{e0}$)? Each choice also
shifts $\omega_{pe}/\omega_{ce}$, $\lambda_{D0}/\rho_{e0}$ and $L = 12\pi\ell_{e0}$.

**O-6 · Poisson solver for the baseline:** the prototype's FD solver (D-7), or FFT with zero-mean potential as in
PICASO? The other can become a later variant.

**O-7 · Reproducibility:** the prototype uses `np.random.rand` without a seed. Proposal: a fixed seed with
`np.random.default_rng(seed)`, printed at start.

**O-8 · Speed.** In pure Python the linear phase of the reference case (40 000 particles × ~4×10⁴ steps) will take of
the order of an hour [estimate, to be measured]. Introduce numba when it becomes a bottleneck.

**O-9 · Particles per cell for 1D noise:** is $N_{ppc} = 200$, Bello's 2D value, enough in 1D? Check during T4.
