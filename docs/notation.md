# Notation — TFM

The single source of truth for symbols in the code, the report and the defense. Rule: **one symbol = one meaning**.
- The tutor's code names in `prototypes/conservation_test.py` are kept. New names follow the same style.
- To add or change a symbol, edit this file first and log the change in `decisions.md`.
- Rewritten 2026-11-29: the simulated coordinate is now $x$, as in the tutor's code, and the axes are relabelled with
  respect to Bello et al. (S-2).

**Units.** SI throughout.
- Temperatures are stored **in joules** in the code (e.g. `Te = 10.0*e`) and quoted **in eV** in text and plots.
- Angular frequencies $\omega$ are in rad/s in the code. Text and plots may quote $f = \omega/2\pi$ in Hz, always
  labelled, e.g. "$\omega_r/2\pi = 46.6$ MHz". Bello's tables quote $\omega/2\pi$ while writing "ω".

**Subscripts.** `0` = initial equilibrium value; $s \in \{e, i\}$ = species.

## Axes (Hall thruster analogy)
| Direction | Ours | Unit vector | Bello et al. | Role |
|---|---|---|---|---|
| Azimuthal | $x$ | $\mathbf 1_x$ | $y$ | **Simulated 1D periodic coordinate**; direction of the $\mathbf E_0\times\mathbf B_0$ drift |
| Axial | $y$ | $\mathbf 1_y$ | $z$ | Direction of $\mathbf E_0$ and of the anomalous current (not resolved) |
| Radial | $z$ | $\mathbf 1_z$ | $x$ | Direction of $\mathbf B_0$ (not resolved) |

- The set is right-handed: $\mathbf 1_y\times\mathbf 1_z = \mathbf 1_x$, so $\mathbf E_0\times\mathbf B_0$ points along
  $+\mathbf 1_x$.
- Phase space is 1D3V: position $x$, velocity $(v_x, v_y, v_z)$.
- When quoting Bello, translate: their $u_{ye0}, k_y, E_y, j_{ze}, L_y$ are our $u_{xe0}, k_x, E_1, j_{ye}, L$.

## Physical constants (tutor's names)
| Symbol | Code | Value |
|---|---|---|
| $e$ | `e` | 1.60217663e-19 C |
| $m_e$ | `me` | 9.1093837e-31 kg |
| $m_i$ | `mi` | Prototype: Xe, 2.1801714e-25 kg. Reference case: proton mass 1.67262192e-27 kg (D-10) |
| $\varepsilon_0$ | `eps0` | 8.8541878188e-12 F/m |

## Applied fields and equilibrium
| Symbol | Code | Meaning |
|---|---|---|
| $n_0$ | `n` (prototype) | Equilibrium density. Written $n_0$ in text |
| $T_{e0},\ T_{i0}$ | `Te`, `Ti` (prototype) | Equilibrium temperatures, in J in the code. Reference case: cold ions, $T_{i0} = 0$ |
| $B_0$ | `B0` | Applied magnetic field, along $+\mathbf 1_z$ (radial) |
| $E_0$ | `E0` | Applied electric field, along $+\mathbf 1_y$ (axial), felt **by electrons only** |
| $u_{xe0} = E_0/B_0$ | `uxe0` | Electron $\mathbf E_0\times\mathbf B_0$ drift velocity, along $+\mathbf 1_x$ |

## Characteristic scales
| Symbol | Code | Definition |
|---|---|---|
| $c_{e0}$ | `ce0` | $\sqrt{T_{e0}/m_e}$, electron thermal speed (Bello's definition) |
| $\bar c_e$ | `c_bar_e` (prototype) | $\sqrt{8T_{e0}/(\pi m_e)}$, mean electron speed. Only in the prototype's CFL print |
| $c_{s0}$ | `cs0` | $\sqrt{T_{e0}/m_i}$, ion sound speed |
| $\lambda_{D0}$ | `l_debye` (prototype) | $\sqrt{\varepsilon_0T_{e0}/(n_0e^2)}$, Debye length |
| $\omega_{pe0},\ \omega_{pi0}$ | `omega_pe` (prototype), `omega_pi` | $\sqrt{n_0e^2/(\varepsilon_0m_s)}$, plasma frequencies |
| $\omega_{ce},\ \omega_{ci}$ | `omega_ce`, `omega_ci` | $eB_0/m_s$, cyclotron frequencies (positive numbers) |
| $\omega_{lh}$ | `omega_lh` | $\sqrt{\omega_{ce}\omega_{ci}}$, lower-hybrid frequency (as in Bello's table) |
| $\rho_{e0}$ | `rho_e` | $c_{e0}/\omega_{ce}$, electron Larmor radius |
| $\ell_{e0}$ | `ell_e` | $u_{xe0}/\omega_{ce}$, drift gyroradius |
| $M_e$ | `Me` | $u_{xe0}/c_{e0}$, electron drift Mach number. Compared with the **electron thermal speed**, not the sound speed. Subsonic: $M_e < 1$; supersonic: $M_e > 1$ |
| v_ti | `vti` | sqrt(Ti/mi), ion thermal speed |
| T_pe, T_pi | `T_pe`, `T_pi` | 2*pi/omega_pe, 2*pi/omega_pi: plasma periods |

## Grid and time (tutor's names)
| Symbol | Code | Meaning |
|---|---|---|
| $n_x$ | `nx` | Number of **nodes**. Node `nx-1` duplicates node 0 (periodic) |
| $N_c = n_x - 1$ | `nx-1` | Number of **cells** (Bello: $N_y$) |
| $x_{min},\ x_{max}$ | `xmin`, `xmax` | Domain ends |
| $L = x_{max} - x_{min}$ | `xmax - xmin` | Domain length (Bello: $L_y$) |
| $\Delta x$ | `dx` | Cell size, `(xmax - xmin)/(nx-1)` |
| $x_j$ | `x[j]` | Node positions, `np.linspace(xmin, xmax, nx)` |
| $\Delta t,\ N_t$ | `dt`, `Nt` | Time step, number of steps |
| superscript $n$ | — | Time level $t^n = n\Delta t$; half levels $n\pm\tfrac12$ for leapfrog/Boris velocities |

Indices:
- Node index: $j$ in text; the tutor's loops use `i` in code. In text, subscript $i$ means ions.
- Particle index: $p$ (`p`).
- Time level: superscript $n$.

## Particles (tutor's names)
| Symbol | Code | Meaning |
|---|---|---|
| $N_{ppc}$ | `Nppc` | Macroparticles per cell, per species |
| $N_p$ | `Np` | Macroparticles per species, `Nppc*(nx-1)`. Same for both species |
| $w$ | `w` | Weight, `n*dx/Nppc` (physical particles per unit transverse area). Equal and constant |
| $\xi_p = (x_p - x_{min})/\Delta x$ | `pos_e`, `pos_i` | Position **in cell units**, wrapped with `% (nx-1)` |
| $\mathbf v_p$ | `vel_e`, `vel_i` | Velocity in m/s. Prototype: 1 component ($v_x$). From T2: 3 components (storage: O-2) |
| $q_s/m_s$ | `q_m` | Charge-to-mass ratio passed to the movers |

## Fields and moments (tutor's names)
| Symbol | Code | Meaning |
|---|---|---|
| $\phi$ | `phi` | Potential of the self-consistent field |
| — | `A`, `rhs` | FD Laplacian matrix ($\approx\partial^2/\partial x^2$, last row = gauge) and right-hand side |
| $E_1 = -\partial\phi/\partial x$ | `E_nodes` (length `nx`), `E_cells` (length `nx-1`) | Self-consistent field at nodes / cell centres |
| $n_e,\ n_i$ | `ne`, `ni` | **Macroparticle count per node** in the code. Physical density = `ne*w/dx` |
| $\rho$ | — | $e(n_i - n_e)$, charge density |
| $j_{ye}$ | `jye` | Axial electron current density: the **anomalous-transport** diagnostic |

Poisson: $\partial^2\phi/\partial x^2 = -\rho/\varepsilon_0$. In the code: `rhs = e*(ne-ni)/eps0*w/dx`.

## Boris integrator (Hockney & Eastwood §4-7-1)
| Symbol | Code (proposed) | Meaning |
|---|---|---|
| $\boldsymbol\Omega = q\mathbf B/m$ | `Omega` | Signed gyrofrequency vector (H&E Eq. 4-90). Electrons: $\boldsymbol\Omega = -\omega_{ce}\mathbf 1_z$ |
| $\mathbf v^{n-1/2},\ \mathbf v^{n+1/2}$ | — | Velocities at half time levels (H&E write $DT$ for $\Delta t$) |
| $\mathbf v_1^*,\ \mathbf v_2^*,\ \mathbf v_3^*$ | `v1`, `v2`, `v3` | Intermediate velocities of H&E Eqs. 4-99 to 4-103 |

## Linear theory (Bello §II, in our axes)
| Symbol | Meaning |
|---|---|
| $k_x$ | Wavenumber along $x$ |
| $n_\lambda$ | Mode number: $k_x = 2\pi n_\lambda/L$. Bello calls it $n$; renamed so it clashes neither with density nor with the time level |
| $\omega = \omega_r + i\gamma$ | Complex frequency; $\gamma$ = growth rate |
| $\omega_e = \omega - k_xu_{xe0}$ | Electron Doppler-shifted frequency |
| $b_e = k_x^2\rho_{e0}^2$ | Bessel-function argument in $g(\omega_e, b_e; \omega_{ce})$ (Bello Eq. 2) |
| $m$ | Cyclotron resonance index ($\omega_e \approx m\omega_{ce}$) |
| $\omega_{IA}$ | Ion-acoustic frequency (Bello Eq. 5) |

## Diagnostics (tutor's names)
| Symbol | Code | Meaning |
|---|---|---|
| $P_s$ | `mom_e`, `mom_i` | $\sum_p m_s v_{x,p}$, **unweighted** (physical value = `w*mom`) |
| $K_s$ | `ene_e`, `ene_i` | $\sum_p \tfrac12 m_s v_p^2$, **unweighted** |
| $W_E$ | `ene_f` | $\sum_j \tfrac12\varepsilon_0 E_j^2\Delta x$ using `E_cells`: physical, per unit transverse area. The prototype compares it with $K_s$ as `ene_f/w` |
| $\mathcal E$ | — | Total energy (field + species). In the ECDI setup it obeys $d\mathcal E/dt = E_0\langle j_{ye}\rangle L$ |
