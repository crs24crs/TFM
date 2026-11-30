
import numba as nb
import os                      # to create the output folder
import time                    # to measure the run time
import math
import numpy as np
import matplotlib.pyplot as plt
from tqdm import tqdm          # progress bar; tqdm(range(Nt)) behaves like range(Nt)
from scipy.special import erfinv
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve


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

def move_particlesMC(q_m,dt,dx,nx,Np,pos,vel,E):
    # Momentum-conserving mover: E read from the two nearest NODES with the
    # same linear weights used to deposit the charge.
    for p in range(Np):
        ip = pos[p]
        i  = math.floor(ip)

        E0 = E[i]
        E1 = E[i+1]
        w0 = 1 - (ip-i)
        w1 = (ip-i)

        Ep = E0*w0+E1*w1

        vel[p] += q_m*Ep*dt
        pos[p] += vel[p]*dt/dx            # positions are in cell units -> divide by dx
        if abs(vel[p])*dt/dx>1.0:         # CHANGED: abs(), so particles moving left are checked too
            print(vel[p]*dt/dx)
        pos[p]  = pos[p] % (nx-1)         # periodic wrap

def move_particlesMC2(q_m,dt,dx,nx,Np,pos,vel,E):
    # Experimental: linear interpolation from CELL-CENTRE values (half-cell shift). So midway between the other two.
    E_temp = np.append(E,E[0])
    for p in range(Np):
        ip = (pos[p] - 0.5) % (nx - 1 )
        i  = math.floor( ip )

        E0 = E_temp[i]
        E1 = E_temp[i+1]
        w0 = 1 - (ip-i)
        w1 = (ip-i)

        Ep = E0*w0+E1*w1

        vel[p] += q_m*Ep*dt
        pos[p] += vel[p]*dt/dx
        pos[p]  = pos[p] % (nx-1)

def move_particlesEC(q_m,dt,dx,nx,Np,pos,vel,E):
    # Energy-conserving mover: E of the CELL that contains the particle.
    for p in range(Np):
        ip = pos[p]
        i  = math.floor(ip)

        Ep = E[i]

        vel[p] += q_m*Ep*dt
        pos[p] += vel[p]*dt/dx
        pos[p]  = pos[p] % (nx-1)

def get_density(Np,pos,n):
    # CIC (Cloud in Cell) deposition: each macroparticle is shared between its two nearest nodes.
    # n is a COUNT of macroparticles per node; physical density = n*w/dx.
    for p in range(Np):
        ip = pos[p]
        i  = math.floor(ip)
        n[i]   += 1 - (ip-i)
        n[i+1] += (ip-i)

    n[0]  += n[-1]          # fold the duplicated last node onto node 0
    n[-1]  = 1.0 * n[0]     # and copy it back. Essentially sum first and last nodes.

def get_matrix(dx,nx):
    # Sparse finite-difference Laplacian ???, periodic, with the last row replaced by
    # phi[nx-1] = 0. Correct only if the net charge is zero.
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
    # rows 1 ... nx-2: standard stencil (???) (1, -2, 1)/dx^2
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
    # last row: phi[nx-1] = rhs[nx-1] = 0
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
    # significant digits; "{name:<40}" pads (?) the text to 40 characters, left-aligned.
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
out_dir = os.path.join("outputs", "T0")


# ----------------------------------------------------------------------------
# Physical constants and plasma parameters
# ----------------------------------------------------------------------------

me = 9.1093837E-31
mi = 2.1801714E-25          # xenon
e  = 1.60217663E-19
eps0= 8.8541878188E-12
amu = 1.66053907E-27        # atomic mass unit, only used to print mi in u

n  = 1.0E17                 # density of each species [m^-3]
Te = 10.0*e                 # electron temperature, in J
Ti = 1.0*e                  # ion temperature, in J

# Derived plasma scales
omega_pe  = np.sqrt(n*(e**2)/(me*eps0))     # electron plasma frequency [rad/s]
omega_pi  = np.sqrt(n*(e**2)/(mi*eps0))     # ion plasma frequency [rad/s]
l_debye   = np.sqrt(eps0 * Te/(n*e**2))     # Debye length [m]
c_bar_e   = np.sqrt(8*Te/(np.pi * me))      # mean electron speed [m/s]
ce0       = np.sqrt(Te/me)                  # electron thermal speed = spread of each velocity component [m/s]
vti       = np.sqrt(Ti/mi)                  # ion thermal speed [m/s]
T_pe      = 2*np.pi/omega_pe                # electron plasma period [s]
T_pi      = 2*np.pi/omega_pi                # ion plasma period [s]


# ----------------------------------------------------------------------------
# Mesh, time and particles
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
# Console output
# ----------------------------------------------------------------------------

print_title("PLASMA (uniform, field-free, periodic 1D1V)")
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
print()
print(f"  Mover: {mover}    Random seed: {seed}")


# ----------------------------------------------------------------------------
# Initial particles
# ----------------------------------------------------------------------------

np.random.seed(seed)        # fixes the sequence of random numbers below

pos_i = np.zeros(Np)
vel_i = np.zeros(Np)
pos_e = np.zeros(Np)
vel_e = np.zeros(Np)

# uniform positions in [0, nx-1) cell units; Maxwellian velocities by inverse-CDF sampling ???
pos_i[:Np] = (nx-1)*np.random.rand(Np)
vel_i[:Np] = np.sqrt(2.0*Ti/mi)*erfinv(2.0*np.random.rand(Np)-1.0)

pos_e[:Np] = (nx-1)*np.random.rand(Np)
vel_e[:Np] = np.sqrt(2.0*Te/me)*erfinv(2.0*np.random.rand(Np)-1.0)

vel_e_initial = vel_e.copy()   # .copy() makes an independent array (not a second name for the same one)


# ----------------------------------------------------------------------------
# Arrays for fields and outputs
# ----------------------------------------------------------------------------

ne      = np.zeros(nx)
ni      = np.zeros(nx)
phi     = np.zeros(nx)
rhs     = np.zeros(nx)
E_nodes = np.zeros(nx)
E_cells = np.zeros(nx-1)

mom_e = np.zeros(Nt)   # sum of m*v over electrons (unweighted)
mom_i = np.zeros(Nt)
ene_e = np.zeros(Nt)   # sum of 0.5*m*v^2 over electrons (unweighted)
ene_i = np.zeros(Nt)
ene_f = np.zeros(Nt)   # field energy, sum of 0.5*eps0*E^2*dx  [J/m^2]
cfl_e = np.zeros(Nt)   # max |v_e| * dt / dx at each step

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

    # see the current state
    for i in range(nx-1):
        ene_f[t] += 0.5*eps0*E_cells[i]*E_cells[i]*dx

    for p in range(Np):
        mom_e[t] += me*vel_e[p]
        mom_i[t] += mi*vel_i[p]
        ene_e[t] += 0.5*me*vel_e[p]*vel_e[p]
        ene_i[t] += 0.5*mi*vel_i[p]*vel_i[p]

    cfl_e[t] = np.max(np.abs(vel_e))*dt/dx

    # move particles with the chosen mover
    if mover == "MC":
        move_particlesMC(-e/me,dt,dx,nx,Np,pos_e,vel_e,E_nodes)
        move_particlesMC(+e/mi,dt,dx,nx,Np,pos_i,vel_i,E_nodes)
    elif mover == "EC":
        move_particlesEC(-e/me,dt,dx,nx,Np,pos_e,vel_e,E_cells)
        move_particlesEC(+e/mi,dt,dx,nx,Np,pos_i,vel_i,E_cells)
    elif mover == "MC2":
        move_particlesMC2(-e/me,dt,dx,nx,Np,pos_e,vel_e,E_cells)
        move_particlesMC2(+e/mi,dt,dx,nx,Np,pos_i,vel_i,E_cells)

    # deposit particles, solve Poisson (interpolation), compute E
    get_density(Np,pos_e,ne)
    get_density(Np,pos_i,ni)
    rhs       = e*(ne-ni)/eps0*w/dx
    rhs[nx-1] = 0.0
    phi       = spsolve(A,rhs)
    getE_cells(dx,nx,phi,E_cells)
    getE_nodes(dx,nx,phi,E_nodes)

run_time = time.time() - start_time


# ----------------------------------------------------------------------------
# Post-processing of physical quantities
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

# Physical densities, potential and field at the end of the run
ne_phys = ne*w/dx
ni_phys = ni*w/dx


# ----------------------------------------------------------------------------
# Results
# ----------------------------------------------------------------------------

print_title(f"RESULTS  (mover {mover})")
print_value("Run time", run_time, "s")
print_value("Mean electron kinetic energy, start", Ke_eV[0], "eV", "(expected ~Te/2 for 1V)")
print_value("Mean electron kinetic energy, end", Ke_eV[-1], "eV")
print_value("Mean ion kinetic energy, start", Ki_eV[0], "eV", "(expected ~Ti/2)")
print_value("Mean ion kinetic energy, end", Ki_eV[-1], "eV")
print_value("Field energy per electron, start", WE_eV[0], "eV", "(noise of random loading)")
print_value("Field energy per electron, end", WE_eV[-1], "eV")
print_value("Total energy error, final", energy_error[-1], "", "(relative)")
print_value("Total energy error, max |.|", np.max(np.abs(energy_error)), "", "(relative)")
print_value("Momentum change, max |.|", np.max(np.abs(momentum_change)), "", "(in units of ion thermal-noise momentum)")
print_value("Max CFL number max|v_e| dt/dx", np.max(cfl_e), "", "(must stay < 1)")


# ----------------------------------------------------------------------------
# Plots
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
ax[0].set_title(f"Energy budget  (mover {mover})")
ax[0].legend()
ax[0].grid(alpha=0.3)
top = ax[0].secondary_xaxis("top", functions=(ns_to_periods, periods_to_ns))
top.set_xlabel("Time [electron plasma periods]")

ax[1].plot(time_ns, WE_eV, color="tab:red")
ax[1].set_ylabel("Field energy per electron [eV]")
ax[1].set_xlabel("Time [ns]")
ax[1].grid(alpha=0.3)
ax[1].set_title("Electric-field energy: exchanged with electron kinetic energy at the plasma frequency",
                fontsize=9)
fig1.tight_layout()
fig1.savefig(os.path.join(out_dir, f"energy_budget_{mover}.png"), dpi=150)


# Figure 2: conservation errors -----------------------------------------------
fig2, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
ax[0].plot(time_ns, energy_error, "k")
ax[0].set_ylabel(r"$(W - W_0)/W_0$")
ax[0].set_title(f"Total energy error, relative  (mover {mover})")
ax[0].grid(alpha=0.3)

ax[1].plot(time_ns, momentum_change, "k")
ax[1].set_ylabel(r"$(P - P_0)\,/\,(\sqrt{N_p}\,m_i v_{ti} w)$")
ax[1].set_title("Total momentum change, in units of the ions' thermal-noise momentum")
ax[1].set_xlabel("Time [ns]")
ax[1].grid(alpha=0.3)
fig2.tight_layout()
fig2.savefig(os.path.join(out_dir, f"conservation_{mover}.png"), dpi=150)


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
maxwellian = np.exp(-v_plot**2/(2*ce0**2))/(np.sqrt(2*np.pi)*ce0)

fig4, ax = plt.subplots(1, 2, figsize=(11, 4.5))
ax[0].hist(vel_e_initial/1e3, bins=80, density=True, histtype="step", label="Initial")
ax[0].hist(vel_e/1e3, bins=80, density=True, histtype="step", label="Final")
ax[0].plot(v_plot/1e3, maxwellian*1e3, "k--", lw=1, label=f"Maxwellian, Te = {Te/e:.0f} eV")
ax[0].set_xlabel(r"Electron velocity $v_x$ [km/s]")
ax[0].set_ylabel("Probability density [s/km]")
ax[0].set_title("Electron velocity distribution")
ax[0].legend()
ax[0].grid(alpha=0.3)

n_show = min(3000, Np)                  # plot only some electrons so the figure stays readable
ax[1].plot(pos_e[:n_show]*dx*1e3, vel_e[:n_show]/1e3, ".", ms=1, alpha=0.5)
ax[1].set_xlabel("x [mm]")
ax[1].set_ylabel(r"$v_x$ [km/s]")
ax[1].set_title(f"Electron phase space at the end ({n_show} shown)")
ax[1].grid(alpha=0.3)
fig4.tight_layout()
fig4.savefig(os.path.join(out_dir, f"electrons_{mover}.png"), dpi=150)

print()
print(f"  Figures saved in {out_dir}")
plt.show()
