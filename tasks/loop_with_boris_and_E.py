# ============================================================================
#
#   1. Velocities now have 3 components (1D3V): velx, vely, velz for each species.
#      Positions are still only x.
#   2. The particles are moved with the Boris integrator (boris.py) instead of
#      leapfrog. Electrons feel the magnetic field B0 (along z) and
#      the applied field E0 (along y). Ions feel neither.
#   3. The three ways of reading E at the particle (MC, EC, MC2) are kept and
#      still chosen with the variable `mover`. Boris only changes the velocity
#      update, not how E is read from the grid.
#   4. Momentum check only when B0 = 0: with B0 the magnetic force is an
#      external force, so the total momentum is NOT conserved physically.
#   5. Applied electric field E0 along y (to electrons only). The electrons start
#      drifting at u_xe0 = E0/B0 along x (a "drifting Maxwellian", like in Bello),
#      which is an exact equilibrium of the single-particle motion.
#   7. With E0, total energy is not conserved: E0 does work on electrons moving
#      along y. The energy check becomes the balance in Bello (Eq. 13):
#          dW/dt = E0 * <j_ye> * L      (per m^2 of transverse area)
#      and the axial electron current <j_ye> (the anomalous-transport
#      diagnostic) is recorded.
#
# ============================================================================

import os                      # to create the output folder
import time                    # to measure the run time
import math
import numpy as np
import matplotlib.pyplot as plt
from tqdm import tqdm          # progress bar; tqdm(range(Nt)) behaves like range(Nt)
from scipy.special import erfinv
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve
from boris import boris_push    # the Boris integrator


# ----------------------------------------------------------------------------
# Functions
# ----------------------------------------------------------------------------

def getE_nodes(dx,nx,phi,E):
    # E at the nodes, central difference: E_j = -(phi_{j+1} - phi_{j-1}) / (2 dx)
    for i in range(1,nx-1):
        E[i] = -0.5*(phi[i+1]-phi[i-1])/dx
    # node 0 and node nx-1 are the same point: periodic neighbours are 1 and nx-2
    E[0]  = -0.5*(phi[1]-phi[nx-2])/dx
    E[-1] = -0.5*(phi[1]-phi[nx-2])/dx

def getE_cells(dx,nx,phi,E):
    # E at the cell centres: E_{j+1/2} = -(phi_{j+1} - phi_j) / dx
    for i in range(nx-1):
        E[i] = - (phi[i+1]-phi[i])/dx

def move_particles_boris(q_m, E0y, B0z, dt, dx, nx, Np, pos, velx, vely, velz, E, mover):
    # Moves all particles of one species by one time step:
    #   1. read the self-consistent field E_x at the particle (3 options, see below)
    #   2. update the velocity with Boris: E_x from the grid, E0 along y, B0 along z
    #   3. move the particle along x with the new v_x (positions in cell units)
    #
    # mover = "MC"  : E at the NODES, linear (CIC) weights -> momentum-conserving
    # mover = "EC"  : E of the CELL that contains the particle -> energy-conserving
    # mover = "MC2" : linear interpolation from cell-centre values (experimental)
    # The E array passed in must match: E_nodes for "MC", E_cells for "EC" and "MC2".

    if mover == "MC2":
        E_temp = np.append(E, E[0])     # periodic neighbour for the last cell centre

    for p in range(Np):

        # 1. self-consistent field at the particle
        if mover == "MC":
            ip = pos[p]
            i  = math.floor(ip)
            Ex = E[i]*(1 - (ip-i)) + E[i+1]*(ip-i)
        elif mover == "EC":
            i  = math.floor(pos[p])
            Ex = E[i]
        elif mover == "MC2":
            ip = (pos[p] - 0.5) % (nx-1)
            i  = math.floor(ip)
            Ex = E_temp[i]*(1 - (ip-i)) + E_temp[i+1]*(ip-i)

        # 2. Boris velocity update: v at t^(n-1/2) -> v at t^(n+1/2)
        #    E = (Ex from the plasma, E0y applied, 0),   B = (0, 0, B0z)
        velx[p], vely[p], velz[p] = boris_push(velx[p], vely[p], velz[p],
                                               Ex, E0y, 0.0, B0z, q_m, dt)

        # 3. move along x (cell units) and wrap around the periodic box
        pos[p] += velx[p]*dt/dx
        if abs(velx[p])*dt/dx > 1.0:
            print("Warning: particle crossed more than one cell:", velx[p]*dt/dx)
        pos[p] = pos[p] % (nx-1)

def get_density(Np,pos,n):
    # CIC deposition: each macroparticle is shared between its two nearest nodes.
    # n is a COUNT of macroparticles per node; physical density = n*w/dx.
    for p in range(Np):
        ip = pos[p]
        i  = math.floor(ip)
        n[i]   += 1 - (ip-i)
        n[i+1] += (ip-i)

    n[0]  += n[-1]          # fold the duplicated last node onto node 0
    n[-1]  = 1.0 * n[0]     # and copy it back

def get_matrix(dx,nx):
    # Sparse finite-difference Laplacian, periodic, with the last row replaced by
    # phi[nx-1] = 0 (the gauge). Correct only if the net charge is zero.
    dx2 = dx*dx
    data = []
    row  = []
    col  = []

    # row 0: neighbours are node 1 and node nx-2 (periodic)
    data.append( -2.0 / dx2 )
    row.append(0)
    col.append(0)
    data.append( 1.0 / dx2 )
    row.append(0)
    col.append(0+1)
    data.append( 1.0 / dx2 )
    row.append(0)
    col.append(nx-2)
    # rows 1 ... nx-2: standard stencil (1, -2, 1)/dx^2
    for i in range(1,nx-1):
        data.append( -2.0 / dx2 )
        row.append(i)
        col.append(i)
        data.append( 1.0 / dx2 )
        row.append(i)
        col.append(i+1)
        data.append( 1.0 / dx2 )
        row.append(i)
        col.append(i-1)
    # last row: phi[nx-1] = rhs[nx-1] = 0  (gauge)
    data.append( 1 )
    row.append(nx-1)
    col.append(nx-1)

    A = csr_matrix((data,(row,col)), dtype=float,shape=(nx,nx))
    return A


# ----------------------------------------------------------------------------
# Small helpers for the console output
# ----------------------------------------------------------------------------

def print_title(text):
    print()
    print(text)
    print("-" * len(text))

def print_value(name, value, unit="", note=""):
    # f-strings: f"{value:12.5g}" writes the number in 12 characters with 5
    # significant digits; "{name:<40}" pads the text to 40 characters, left-aligned.
    print(f"  {name:<40} {value:12.5g}  {unit:<8} {note}")

def print_check(name, value, limit, rule):
    # Prints a resolution number, the rule it should satisfy, and OK / CHECK.
    if value < limit:
        status = "OK"
    else:
        status = "CHECK"
    print(f"  {name:<40} {value:12.5g}  {rule:<22} {status}")


# ----------------------------------------------------------------------------
# Run settings
# ----------------------------------------------------------------------------

mover = "MC"    # "MC" = momentum-conserving, "EC" = energy-conserving, "MC2" = experimental
seed  = 1       # same seed -> same initial particles -> runs can be compared one to one
B0    = 0.02    # applied magnetic field along z [T] (Bello: 200 G). Set 0.0 to switch it off.
E0    = 1.0E4   # applied electric field along y [V/m] (Bello: 1e4). Electrons only.
out_dir = os.path.join("outputs", "T1")


# ----------------------------------------------------------------------------
# Physical constants and plasma parameters (tutor's values)
# ----------------------------------------------------------------------------

me = 9.1093837E-31
mi = 2.1801714E-25          # xenon
e  = 1.60217663E-19
eps0= 8.8541878188E-12
amu = 1.66053907E-27        # atomic mass unit, only used to print mi in u

n  = 1.0E17                 # density of each species [m^-3]
Te = 10.0*e                 # electron temperature, stored in J
Ti = 1.0*e                  # ion temperature, stored in J

# Derived plasma scales
omega_pe  = np.sqrt(n*(e**2)/(me*eps0))     # electron plasma frequency [rad/s]
omega_pi  = np.sqrt(n*(e**2)/(mi*eps0))     # ion plasma frequency [rad/s]
l_debye   = np.sqrt(eps0 * Te/(n*e**2))     # Debye length [m]
c_bar_e   = np.sqrt(8*Te/(np.pi * me))      # mean electron speed [m/s]
ce0       = np.sqrt(Te/me)                  # electron thermal speed = spread of each velocity component [m/s]
vti       = np.sqrt(Ti/mi)                  # ion thermal speed [m/s]
T_pe      = 2*np.pi/omega_pe                # electron plasma period [s]
T_pi      = 2*np.pi/omega_pi                # ion plasma period [s]
omega_ce  = e*B0/me                         # electron cyclotron frequency [rad/s]
if B0 > 0:
    uxe0 = E0/B0                            # E0 x B0 drift velocity, along +x [m/s]
else:
    uxe0 = 0.0                              # no magnetic field -> no drift (E0 must then be 0 too)
if B0 == 0 and E0 != 0:
    raise ValueError("E0 without B0 would just accelerate the electrons forever: set B0 > 0")


# ----------------------------------------------------------------------------
# Mesh, time and particles (tutor's values)
# ----------------------------------------------------------------------------

nx = 201 # number of nodes = Ncells + 1
xmin = 0.0
xmax = 10.0E-3
dx = (xmax - xmin)/(nx-1)
x = np.linspace(xmin,xmax,nx)

dt = 1E-12
Nt = 1000

Nppc = 100
Np   = Nppc*(nx-1)
w    = n*dx/Nppc            # real particles per macroparticle, per m^2 of transverse area


# ----------------------------------------------------------------------------
# Console: what is being simulated
# ----------------------------------------------------------------------------

print_title("PLASMA (uniform, periodic, 1D3V)")
print_value("Density of each species n", n, "m^-3")
print_value("Electron temperature Te", Te/e, "eV")
print_value("Ion temperature Ti", Ti/e, "eV")
print_value("Ion mass mi", mi/amu, "u", "(xenon)")
print_value("Debye length l_debye", l_debye*1e6, "um")
print_value("Electron plasma frequency f_pe = w_pe/2pi", omega_pe/(2*np.pi)/1e9, "GHz")
print_value("Electron plasma period", T_pe*1e9, "ns")
print_value("Ion plasma period", T_pi*1e9, "ns")
print_value("Electron thermal speed ce0 = sqrt(Te/me)", ce0/1e3, "km/s")
print_value("Ion thermal speed vti = sqrt(Ti/mi)", vti/1e3, "km/s")

print_title("APPLIED FIELDS (electrons only; ions feel neither)")
print_value("Magnetic field B0 (along z)", B0*1e4, "G")
print_value("Electric field E0 (along y)", E0, "V/m")
if B0 > 0:
    rho_e = ce0/omega_ce                    # electron Larmor radius [m]
    print_value("Cyclotron frequency f_ce = omega_ce/2pi", omega_ce/(2*np.pi)/1e9, "GHz")
    print_value("Cyclotron period", 2*np.pi/omega_ce*1e9, "ns")
    print_value("Electron Larmor radius rho_e = ce0/omega_ce", rho_e*1e6, "um")
    print_value("E x B drift velocity u_xe0 = E0/B0", uxe0/1e3, "km/s")
    print_value("Drift Mach number Me = u_xe0/ce0", uxe0/ce0, "", "(< 1: subsonic)")
    print_value("Drift gyroradius ell_e = u_xe0/omega_ce", uxe0/omega_ce*1e6, "um")

print_title("GRID, TIME AND PARTICLES")
print_value("Domain length L", (xmax-xmin)*1e3, "mm")
print_value("Number of cells (nx-1)", nx-1, "")
print_value("Cell size dx", dx*1e6, "um")
print_value("Time step dt", dt*1e12, "ps")
print_value("Number of steps Nt", Nt, "")
print_value("Simulated time Nt*dt", Nt*dt*1e9, "ns")
print_value("Simulated time in plasma periods", Nt*dt/T_pe, "periods")
print_value("Macroparticles per cell Nppc", Nppc, "")
print_value("Macroparticles per species Np", Np, "")
print_value("Weight w (real particles per macro)", w, "m^-2", "(per m^2 of transverse area)")
print_value("Macroparticles per Debye length", Nppc*l_debye/dx, "", "(per species)")

print_title("RESOLUTION CHECKS")
print_check("dx / l_debye", dx/l_debye, np.pi, "< pi  (grid heating)")
print_check("omega_pe * dt", omega_pe*dt, 0.1, "< 0.1 (plasma osc.)")
print_check("mean speed * dt / dx", c_bar_e*dt/dx, 1.0, "< 1   (CFL)")
if B0 > 0:
    print_check("omega_ce * dt", omega_ce*dt, 0.3, "< 0.3 (gyration)")
    print_check("dx / rho_e", dx/rho_e, 1.0, "< 1   (Larmor radius)")
print()
print(f"  Mover: {mover}    Random seed: {seed}")


# ----------------------------------------------------------------------------
# Initial particles
# ----------------------------------------------------------------------------

np.random.seed(seed)        # fixes the sequence of random numbers below

pos_i  = np.zeros(Np)
velx_i = np.zeros(Np)
vely_i = np.zeros(Np)
velz_i = np.zeros(Np)
pos_e  = np.zeros(Np)
velx_e = np.zeros(Np)
vely_e = np.zeros(Np)
velz_e = np.zeros(Np)

# Uniform positions in [0, nx-1) cell units; Maxwellian velocities by inverse-CDF sampling.
# The order of the random draws is the same as in conservation_test_v2.py for
# positions and v_x, so with the same seed both scripts start from the same particles.
pos_i[:Np]  = (nx-1)*np.random.rand(Np)
velx_i[:Np] = np.sqrt(2.0*Ti/mi)*erfinv(2.0*np.random.rand(Np)-1.0)

pos_e[:Np]  = (nx-1)*np.random.rand(Np)
velx_e[:Np] = np.sqrt(2.0*Te/me)*erfinv(2.0*np.random.rand(Np)-1.0)

# New components (y and z), same Maxwellians
vely_i[:Np] = np.sqrt(2.0*Ti/mi)*erfinv(2.0*np.random.rand(Np)-1.0)
velz_i[:Np] = np.sqrt(2.0*Ti/mi)*erfinv(2.0*np.random.rand(Np)-1.0)
vely_e[:Np] = np.sqrt(2.0*Te/me)*erfinv(2.0*np.random.rand(Np)-1.0)
velz_e[:Np] = np.sqrt(2.0*Te/me)*erfinv(2.0*np.random.rand(Np)-1.0)

# Electrons start drifting along x at the E x B velocity (zero if E0 = 0).
# This is an exact equilibrium of the Boris motion (test B in boris_single_particle.py),
# so it does not matter that leapfrog wants velocities at t^(-1/2): the drift part
# does not change, and the thermal part is random in any case.
velx_e[:Np] = velx_e[:Np] + uxe0

velx_e_initial = velx_e.copy()   # .copy() makes an independent array (not a second name for the same one)


# ----------------------------------------------------------------------------
# Arrays for fields and diagnostics
# ----------------------------------------------------------------------------

ne      = np.zeros(nx)
ni      = np.zeros(nx)
phi     = np.zeros(nx)
rhs     = np.zeros(nx)
E_nodes = np.zeros(nx)
E_cells = np.zeros(nx-1)

mom_e = np.zeros(Nt)   # sum of m*v_x over electrons (unweighted)
mom_i = np.zeros(Nt)
ene_e = np.zeros(Nt)   # sum of 0.5*m*(vx^2+vy^2+vz^2) over electrons (unweighted)
ene_i = np.zeros(Nt)
ene_f = np.zeros(Nt)   # field energy, sum of 0.5*eps0*E^2*dx  [J/m^2]
cfl_e = np.zeros(Nt)   # max |v_x| * dt / dx of the electrons at each step
vy_sum_e = np.zeros(Nt)   # sum of v_y over electrons (unweighted) -> axial current

A = get_matrix(dx,nx)

# initial field
get_density(Np,pos_e,ne)
get_density(Np,pos_i,ni)
rhs       = e*(ne-ni)/eps0*w/dx
rhs[nx-1] = 0.0
phi       = spsolve(A,rhs)
getE_cells(dx,nx,phi,E_cells)
getE_nodes(dx,nx,phi,E_nodes)

if mover not in ["MC", "EC", "MC2"]:
    raise ValueError("mover must be 'MC', 'EC' or 'MC2'")


# ----------------------------------------------------------------------------
# Main PIC loop
# ----------------------------------------------------------------------------

start_time = time.time()

for t in tqdm(range(Nt)):

    ne = ne*0.0
    ni = ni*0.0

    # diagnostics of the current state
    for i in range(nx-1):
        ene_f[t] += 0.5*eps0*E_cells[i]*E_cells[i]*dx

    for p in range(Np):
        mom_e[t] += me*velx_e[p]
        mom_i[t] += mi*velx_i[p]
        ene_e[t] += 0.5*me*(velx_e[p]**2 + vely_e[p]**2 + velz_e[p]**2)
        ene_i[t] += 0.5*mi*(velx_i[p]**2 + vely_i[p]**2 + velz_i[p]**2)

    cfl_e[t] = np.max(np.abs(velx_e))*dt/dx
    vy_sum_e[t] = np.sum(vely_e)

    # move particles with Boris. Electrons: E0 along y and B0 along z. Ions: neither.
    if mover == "MC":
        E_for_mover = E_nodes
    else:
        E_for_mover = E_cells
    move_particles_boris(-e/me, E0,  B0,  dt, dx, nx, Np, pos_e, velx_e, vely_e, velz_e, E_for_mover, mover)
    move_particles_boris(+e/mi, 0.0, 0.0, dt, dx, nx, Np, pos_i, velx_i, vely_i, velz_i, E_for_mover, mover)

    # deposit charge, solve Poisson, compute E
    get_density(Np,pos_e,ne)
    get_density(Np,pos_i,ni)
    rhs       = e*(ne-ni)/eps0*w/dx
    rhs[nx-1] = 0.0
    phi       = spsolve(A,rhs)
    getE_cells(dx,nx,phi,E_cells)
    getE_nodes(dx,nx,phi,E_nodes)

run_time = time.time() - start_time


# ----------------------------------------------------------------------------
# Post-processing: physical quantities
# ----------------------------------------------------------------------------

time_ns = np.arange(Nt)*dt*1e9          # time axis [ns]

# Energies per real particle, in eV. The sums over macroparticles are unweighted,
# so dividing by Np gives the mean per macroparticle = per real particle.
# Field energy is per m^2; dividing by (w*Np) = real electrons per m^2 gives per electron.
Ke_eV = ene_e/(Np*e)
Ki_eV = ene_i/(Np*e)
WE_eV = ene_f/(w*Np*e)
Wtot_eV = Ke_eV + Ki_eV + WE_eV
energy_error = (Wtot_eV - Wtot_eV[0])/Wtot_eV[0]

# Total momentum per m^2 of transverse area [kg m/s / m^2], and a fixed scale:
# the random momentum of the ion population, sqrt(Np)*mi*vti (times w).
P_total = w*(mom_e + mom_i)
P_scale = w*np.sqrt(Np)*mi*vti
momentum_change = (P_total - P_total[0])/P_scale

# Axial electron current, averaged over the box [A/m^2]:
#   <j_ye> = (1/L) * sum over electrons of (-e) * v_y * w
L = xmax - xmin
jye = -e*w*vy_sum_e/L

# Work done by E0 on the electrons since t = 0, per electron [eV]:
#   dW/dt = E0 * <j_ye> * L   (per m^2), accumulated step by step
power_E0 = E0*jye*L                                   # [W/m^2]
work_E0_eV = np.cumsum(power_E0)*dt/(w*Np*e)          # np.cumsum = running sum
work_E0_eV = work_E0_eV - work_E0_eV[0]               # zero at t = 0

# Energy balance: (energy change) - (work done by E0) should stay ~0
balance_error = (Wtot_eV - Wtot_eV[0] - work_E0_eV)/Wtot_eV[0]

# Physical densities, potential and field at the end of the run
ne_phys = ne*w/dx
ni_phys = ni*w/dx


# ----------------------------------------------------------------------------
# Console: results
# ----------------------------------------------------------------------------

print_title(f"RESULTS  (mover {mover})")
print_value("Run time", run_time, "s")
print_value("Mean electron kinetic energy, start", Ke_eV[0], "eV", "(expected ~3Te/2 + me*u_xe0^2/2)")
print_value("Mean electron kinetic energy, end", Ke_eV[-1], "eV")
print_value("Mean ion kinetic energy, start", Ki_eV[0], "eV", "(expected ~3Ti/2)")
print_value("Mean ion kinetic energy, end", Ki_eV[-1], "eV")
print_value("Field energy per electron, start", WE_eV[0], "eV", "(noise of random loading)")
print_value("Field energy per electron, end", WE_eV[-1], "eV")
print_value("Total energy change, final", energy_error[-1], "", "(relative)")
print_value("Work done by E0, final", work_E0_eV[-1]/Wtot_eV[0], "", "(relative to initial energy)")
print_value("Energy balance error, max |.|", np.max(np.abs(balance_error)), "", "(change - work, relative)")
print_value("Axial electron current <j_ye>, mean", np.mean(jye), "A/m^2", "(anomalous transport)")
print_value("   noise level (std over time)", np.std(jye), "A/m^2")
if B0 == 0:
    print_value("Momentum change, max |.|", np.max(np.abs(momentum_change)), "", "(in units of ion thermal-noise momentum)")
else:
    print("  Momentum: not checked. With B0 the magnetic force on the electrons is an external")
    print("  force, so the total momentum is not conserved physically.")
print_value("Max CFL number max|v_x| dt/dx", np.max(cfl_e), "", "(must stay < 1)")


# ----------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------

os.makedirs(out_dir, exist_ok=True)   # creates outputs/T0 if it does not exist

# Top axis in plasma periods: secondary_xaxis converts ns <-> periods with two small functions
def ns_to_periods(t):
    return t*1e-9/T_pe

def periods_to_ns(p):
    return p*T_pe*1e9


# Figure 1: energy budget ----------------------------------------------------
fig1, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
ax[0].plot(time_ns, Ke_eV, label="Electron kinetic")
ax[0].plot(time_ns, Ki_eV, label="Ion kinetic")
ax[0].plot(time_ns, Wtot_eV, "k", label="Total (kinetic + field)")
ax[0].set_ylabel("Energy per particle [eV]")
ax[0].set_title(f"Energy budget  (mover {mover}, B0 = {B0*1e4:.0f} G, E0 = {E0:.0f} V/m)")
ax[0].legend()
ax[0].grid(alpha=0.3)
top = ax[0].secondary_xaxis("top", functions=(ns_to_periods, periods_to_ns))
top.set_xlabel("Time [electron plasma periods]")

ax[1].plot(time_ns, WE_eV, color="tab:red")
ax[1].set_ylabel("Field energy per electron [eV]")
ax[1].set_xlabel("Time [ns]")
ax[1].grid(alpha=0.3)
ax[1].set_title("Energy of the plasma's own electric field (E0 not included)",
                fontsize=9)
fig1.tight_layout()
fig1.savefig(os.path.join(out_dir, f"energy_budget_{mover}.png"), dpi=150)


# Figure 2: energy balance, transport and momentum -------------------------
# Panels: (1) energy change vs work done by E0, (2) axial electron current,
#         (3) momentum change, only when B0 = 0.
if B0 == 0:
    n_panels = 3
else:
    n_panels = 2
fig2, ax = plt.subplots(n_panels, 1, figsize=(8, 3*n_panels), sharex=True)

ax[0].plot(time_ns, energy_error, "k", label="Total energy change")
ax[0].plot(time_ns, work_E0_eV/Wtot_eV[0], "tab:blue", ls="--", label="Work done by E0")
ax[0].plot(time_ns, balance_error, "tab:red", label="Balance error (change - work)")
ax[0].set_ylabel(r"Relative to $W_0$")
ax[0].set_title(f"Energy balance  (mover {mover}, B0 = {B0*1e4:.0f} G, E0 = {E0:.0f} V/m)")
ax[0].legend(fontsize=8)
ax[0].grid(alpha=0.3)

ax[1].plot(time_ns, jye, "k", lw=0.8)
ax[1].axhline(0, color="gray", lw=0.8)
ax[1].set_ylabel(r"$\langle j_{ye}\rangle$ [A/m$^2$]")
ax[1].set_title("Axial electron current (anomalous transport); here only particle noise")
ax[1].grid(alpha=0.3)

if B0 == 0:
    ax[2].plot(time_ns, momentum_change, "k")
    ax[2].set_ylabel(r"$(P - P_0)\,/\,(\sqrt{N_p}\,m_i v_{ti} w)$")
    ax[2].set_title("Total momentum change, in units of the ions' thermal-noise momentum")
    ax[2].grid(alpha=0.3)

ax[-1].set_xlabel("Time [ns]")      # ax[-1] = the last panel
fig2.tight_layout()
fig2.savefig(os.path.join(out_dir, f"energy_balance_{mover}.png"), dpi=150)


# Figure 3: fields at the end of the run ---------------------------------------
x_mm = x*1e3
x_cells_mm = (x[:-1] + 0.5*dx)*1e3     # cell-centre positions for E_cells

fig3, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
ax[0].plot(x_mm, ne_phys, label="Electrons")
ax[0].plot(x_mm, ni_phys, label="Ions")
ax[0].axhline(n, color="k", ls="--", lw=1, label="n (initial mean)")
ax[0].set_ylabel(r"Density [m$^{-3}$]")
ax[0].set_title(f"Fields at t = {Nt*dt*1e9:.2f} ns  (fluctuations = particle noise)")
ax[0].legend()
ax[0].grid(alpha=0.3)

ax[1].plot(x_mm, phi, color="tab:purple")
ax[1].set_ylabel("Potential [V]")
ax[1].grid(alpha=0.3)

ax[2].plot(x_mm, E_nodes, label="E at nodes (MC mover)")
ax[2].plot(x_cells_mm, E_cells, ".", ms=3, label="E at cell centres (EC mover)")
ax[2].set_ylabel("Electric field [V/m]")
ax[2].set_xlabel("x [mm]")
ax[2].legend()
ax[2].grid(alpha=0.3)
fig3.tight_layout()
fig3.savefig(os.path.join(out_dir, f"fields_final_{mover}.png"), dpi=150)


# Figure 4: electron velocity distribution and phase space ---------------------
v_plot = np.linspace(-5*ce0, 5*ce0, 400)
v_plot = v_plot + uxe0                  # centred on the drift velocity
maxwellian = np.exp(-(v_plot - uxe0)**2/(2*ce0**2))/(np.sqrt(2*np.pi)*ce0)

fig4, ax = plt.subplots(1, 2, figsize=(11, 4.5))
ax[0].hist(velx_e_initial/1e3, bins=80, density=True, histtype="step", label="Initial")
ax[0].hist(velx_e/1e3, bins=80, density=True, histtype="step", label="Final")
ax[0].plot(v_plot/1e3, maxwellian*1e3, "k--", lw=1, label=f"Maxwellian, Te = {Te/e:.0f} eV, drift {uxe0/1e3:.0f} km/s")
ax[0].set_xlabel(r"Electron velocity $v_x$ [km/s]")
ax[0].set_ylabel("Probability density [s/km]")
ax[0].set_title("Electron velocity distribution")
ax[0].legend()
ax[0].grid(alpha=0.3)

n_show = min(3000, Np)                  # plot only some electrons so the figure stays readable
ax[1].plot(pos_e[:n_show]*dx*1e3, velx_e[:n_show]/1e3, ".", ms=1, alpha=0.5)
ax[1].set_xlabel("x [mm]")
ax[1].set_ylabel(r"$v_x$ [km/s]")
ax[1].set_title(f"Electron phase space at the end ({n_show} shown)")
ax[1].grid(alpha=0.3)
fig4.tight_layout()
fig4.savefig(os.path.join(out_dir, f"electrons_{mover}.png"), dpi=150)

print()
print(f"  Figures saved in {out_dir}")
plt.show()
