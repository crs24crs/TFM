# CLAUDE.md

Guidance for Claude Code in this repository.

**TFM (MSc thesis) of Carlos Rodríguez Sánchez, UC3M. Supervisor and tutor: Alberto Marín Cebrián.**
- What: a 1D (azimuthal, periodic), collisionless, electrostatic 1D3V particle-in-cell (PIC) code in Python, to study
  the electron cyclotron drift instability (ECDI) and the anomalous electron transport it drives in Hall thrusters.
- How: built task by task from the tutor's prototype, and validated against Bello-Benítez et al. (2025) on the linear
  phase.
- Then: used to compare PIC algorithms and numerical parameters, and later subsonic vs supersonic electron drift.

## Read first
- `docs/scope.md`: goal, model, reference case and the **roadmap with the current task**. Work only on the current
  task; do not add features from later tasks.
- `docs/notation.md`: symbols and code names. **The simulated coordinate is `x`** (the tutor's convention), so the
  axes differ from Bello's: $x$ azimuthal, $y$ axial ($E_0$), $z$ radial ($B_0$).
- `docs/decisions.md`: scope (S), way of working (W), settled numerics (D), pending the tutor (A), open (O). If a
  change conflicts with an entry, stop and say so.

## Who you are working with
Carlos knows the physics better than Python. He has used NumPy and git, but never pytest or numba. He has to
understand and defend every line in front of a committee. Your job is to teach while building, not to deliver code
fast.
- **Plan first.** Use plan mode for anything beyond a trivial edit, and wait for his "go" before editing files.
- **Explain kernels.** You may write the code. For every physics kernel (pusher, deposition, field solve,
  interpolation, diagnostics):
  - first write the equations, citing the source (e.g. Hockney & Eastwood Eq. 4-101);
  - then map each code line to a term in them.
  - Carlos may then change it.
- **`TODO(human)`.** In the Learning output style, leave `TODO(human)` for small pieces where Carlos learns the most
  (e.g. one step of the Boris rotation), not for boilerplate.
- **Explain Python.** Explain each Python concept in one or two lines the first time it appears (slicing, `%`,
  `np.zeros`, `np.cross`, f-strings, in-place modification of arrays passed to functions, …).
- **Prefer the "human" version:** explicit loops, one step per line, descriptive comments in physics terms. Readable
  beats fast or elegant. Any feature is allowed if it is explained.
- **Ask, don't guess.** When something is ambiguous, ask Carlos a question instead of guessing.
- **Never commit or push.** Carlos commits. At the end of a task, suggest a commit message.

## Code conventions (follow the tutor's template)
`prototypes/conservation_test.py` is the tutor's prototype and the template. **Do not modify it.** Copy what you need
into the task folder and extend the copy.
- Flat scripts. Plain functions that take NumPy arrays and modify them in place. The main time loop at the bottom. No
  classes.
- Coordinate `x`. Grid of `nx` nodes, where node `nx-1` duplicates node 0. `dx = (xmax-xmin)/(nx-1)`.
- Particle positions are stored **in cell units**, `pos = x/dx`, and wrapped with `% (nx-1)`.
- Equal, constant weights `w = n*dx/Nppc`, with the same `Np` for both species. This keeps the net charge zero, which
  the Poisson gauge needs (D-5, D-7).
- Use the names in `notation.md` and keep the tutor's names (`pos_e`, `vel_e`, `E_nodes`, `ene_f`, …). For a new
  quantity, propose a name and add it to `notation.md`.
- numba is imported in the prototype but not used. Keep it that way until a run is too slow (W-4, O-8).
- No `src/` and no pytest yet (W-3). Each task has check scripts that print each checked number **next to its expected
  value**, and save plots.

## Layout
- `prototypes/conservation_test.py`: the tutor's prototype (read-only). 1D1V, e⁻ + Xe⁺, no $B$, CIC, FD Poisson.
- `tasks/T<k>_<name>/`: scripts for each task, e.g. `tasks/T1_boris/boris_single_particle.py`.
- `docs/`: scope, notation, decisions, walkthroughs, `notes/T<k>.md` (notes for the tutor).
- `outputs/` and `references/`: git-ignored.

## The prototype in brief (`prototypes/conservation_test.py`)
- **Loop order per step:** record diagnostics → move particles (v, then pos) → deposit (CIC) → Poisson → E.
- **E arrays:** `E_nodes` (length `nx`) feeds `move_particlesMC`. `E_cells` (length `nx-1`) feeds `move_particlesEC`
  and `move_particlesMC2`. The variant is chosen by commenting lines in or out; from T2 the choice becomes a parameter.
- **Poisson:**
  - `A` is the periodic FD Laplacian with its last row replaced by the identity; `rhs[nx-1] = 0` sets the gauge.
  - `rhs = e*(ne-ni)/eps0*w/dx` converts macroparticle counts to physical charge.
- **Diagnostics:** kinetic energy and momentum are summed without weights, so the field energy is compared as
  `ene_f/w`. Velocities are not offset by half a step at the start (O-1), so part of the energy error is a
  time-level mismatch, not the scheme.

## Physics invariants (never violate)
- **Forces on each species (S-2):** electrons feel $E_0\mathbf 1_y + E_1\mathbf 1_x$ and $B_0\mathbf 1_z$. Ions feel
  only $E_1\mathbf 1_x$.
- **Kernel changes need approval.** Never change the pusher, deposition, interpolation or field solve without first
  stating the change mathematically (equations + which conservation property it affects) and getting Carlos's "go".
- **Keep variants selectable.** Algorithm variants (MC/EC movers, later pushers and solvers) are kept and made
  selectable, never overwritten.
- **Keep the pairings explicit:** momentum-conserving (`move_particlesMC`, E at nodes) vs energy-conserving
  (`move_particlesEC`, E at cell centres).
- **Report resolution** whenever parameters change: `dx/l_debye`, `omega_pe*dt`, `omega_ce*dt`,
  `max|v_x|*dt/dx` (< 1).
- **Don't fix plots by editing diagnostics.** Never "fix" a conservation or validation plot by changing the diagnostic
  alone; explain the cause first.
- **Frequencies:** the code works in rad/s. Bello's tables quote $\omega/2\pi$ while writing "ω"; divide by $2\pi$
  before comparing.
- **Terminology:** "oscillations", "instability-driven/anomalous transport". Never "turbulence".

## Workflow for each task
1. Read the current task in `scope.md`, plus the relevant decisions.
2. Plan: equations, files, check script and expected numbers. Wait for "go".
3. Implement in small steps, explaining as you go. Leave `TODO(human)` where useful.
4. Run the check script and report each number next to its expected value. Question suspicious agreement as well as
   disagreement.
5. Draft the closing material: new `decisions.md` / `notation.md` entries, the tutor note `docs/notes/T<k>.md`, and a
   commit message. Carlos reviews and commits.

## Environment and commands
- Windows, PowerShell, PyCharm. Use `python`, not `python3`.
- Dependencies: numpy, scipy, matplotlib, tqdm. numba later.
- Run the prototype: `python prototypes/conservation_test.py`
- Run without blocking on plot windows: `$env:MPLBACKEND='Agg'; python <script>` (save figures to `outputs/`).
- Repository: `C:\Users\crs24\GitHub\TFM\TFM`.
