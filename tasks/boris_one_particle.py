# ============================================================================
#
# Tests the Boris integrator (boris.py) on ONE electron
# Three tests:
#
#   A. Pure magnetic field: the electron must rotate in the x-y plane.
#      - its speed must stay exactly constant (B does no work);
#      - the numerical gyrofrequency must follow Eq. (4-94):
#            tan(omega*dt/2) = Omega*dt/2
#        so it is slightly LOWER than the true omega_ce;
#      - the orbit radius must follow Eq. (4-95):
#            R' = |v|/Omega * 1/cos(omega*dt/2)
#        so it is slightly LARGER than the true Larmor radius.
#      It is run twice: with the baseline time step (which should generate small errors)
#      and with a large time step (omega_ce*dt = 1) where the errors are easier to see.
#
#   B. E x B drift, exact: an electron that starts with exactly the drift
#      velocity u = E0/B0 along x must keep it forever.
#
#   C. E x B drift from rest: the electron draws a cycloid. On average it moves
#      along x at E0/B0 and does NOT move along E (y).
#
# Fields: Bello reference case, B0 = 200 G along z, E0 = 1e4 V/m along y.
# ============================================================================

import os
import numpy as np
import matplotlib.pyplot as plt
from boris import boris_push


# ----------------------------------------------------------------------------
# Small helpers for the console output
# ----------------------------------------------------------------------------

def print_title(text):
    print()
    print(text)
    print("-" * len(text))

def print_value(name, value, unit="", note=""):
    print(f"  {name:<46} {value:14.8g}  {unit:<6} {note}")

def print_compare(name, measured, expected, tolerance):
    # Prints measured vs expected, the relative error, and PASS / FAIL.
    rel_error = abs(measured - expected)/abs(expected)
    if rel_error < tolerance:
        status = "PASS"
    else:
        status = "FAIL"
    print(f"  {name:<34} measured {measured:14.8g}   expected {expected:14.8g}"
          f"   rel. error {rel_error:9.2e}  (tol. {tolerance:.0e})  {status}")


# ----------------------------------------------------------------------------
# Constants and fields
# ----------------------------------------------------------------------------

me = 9.1093837E-31
e  = 1.60217663E-19
q_m = -e/me                 # electron charge-to-mass ratio [C/kg]

B0 = 0.02                   # [T]   = 200 G, along z (radial)
E0 = 1.0E4                  # [V/m] along y (axial)

omega_ce = e*B0/me          # electron cyclotron frequency [rad/s]
u_drift  = E0/B0            # E x B drift speed [m/s], along +x

out_dir = os.path.join("outputs", "T1")
os.makedirs(out_dir, exist_ok=True)

print_title("FIELDS")
print_value("Magnetic field B0 (along z)", B0*1e4, "G")
print_value("Electric field E0 (along y)", E0, "V/m")
print_value("Cyclotron frequency f_ce = omega_ce/2pi", omega_ce/(2*np.pi)/1e9, "GHz")
print_value("Cyclotron period", 2*np.pi/omega_ce*1e9, "ns")
print_value("E x B drift speed E0/B0", u_drift/1e3, "km/s")


# ----------------------------------------------------------------------------
# Test A
# ----------------------------------------------------------------------------

def run_gyration(dt, n_periods, v0):
    """Push one electron in a pure B field. Returns positions and velocities."""
    n_steps = int(n_periods*2*np.pi/(omega_ce*dt))

    # Arrays to store the trajectory. Positions at whole steps t^n,
    # velocities at half steps t^(n+1/2).
    x  = np.zeros(n_steps+1)
    y  = np.zeros(n_steps+1)
    vx = np.zeros(n_steps+1)
    vy = np.zeros(n_steps+1)
    vz = np.zeros(n_steps+1)

    vx[0] = v0              # start moving along x (this is v at t^(-1/2))

    for k in range(n_steps):
        vx[k+1], vy[k+1], vz[k+1] = boris_push(vx[k], vy[k], vz[k],
                                               0.0, 0.0, 0.0, B0, q_m, dt)
        x[k+1] = x[k] + vx[k+1]*dt
        y[k+1] = y[k] + vy[k+1]*dt

    return x, y, vx, vy, vz


v0 = 1.0E6                       # electron speed [m/s], similar to c_e0 at 6 eV
dt_baseline  = 5.0E-12           # Baseline time step
dt_large = 1.0 / omega_ce        # deliberately large: omega_ce*dt = 1

for dt, label in [(dt_baseline, "Baseline time step"), (dt_large, "large time step")]:

    x, y, vx, vy, vz = run_gyration(dt, 200, v0)

    # Speed of the particle at every half step
    speed = np.sqrt(vx**2 + vy**2 + vz**2)

    # Rotation angle of the velocity in one step, from two consecutive velocities:
    #   angle = atan2(cross product, dot product)
    cross = vx[:-1]*vy[1:] - vy[:-1]*vx[1:]
    dot   = vx[:-1]*vx[1:] + vy[:-1]*vy[1:]
    angle_per_step = np.abs(np.mean(np.arctan2(cross, dot)))
    omega_measured = angle_per_step/dt

    # Theory (Eq. 4-94): tan(omega dt/2) = Omega dt/2
    omega_theory = 2*np.arctan(omega_ce*dt/2)/dt

    # Orbit radius: the positions lie on a circle. Centre from the extremes,
    # radius = mean distance to the centre.
    xc = 0.5*(x.max() + x.min())
    yc = 0.5*(y.max() + y.min())
    radius_measured = np.mean(np.sqrt((x - xc)**2 + (y - yc)**2))
    radius_theory   = v0/omega_ce/np.cos(omega_theory*dt/2)     # Eq. (4-95)
    radius_exact    = v0/omega_ce                               # true Larmor radius

    print_title(f"TEST A: GYRATION IN PURE B, {label}  (omega_ce*dt = {omega_ce*dt:.4f})")
    print_value("Steps per gyration", 2*np.pi/(omega_ce*dt), "")
    print_compare("Speed |v| (max deviation)", speed[np.argmax(np.abs(speed - v0))], v0, 1e-12)
    print_compare("Gyrofrequency omega [rad/s]", omega_measured, omega_theory, 1e-10)
    print_compare("Orbit radius [m]", radius_measured, radius_theory, 1e-5)
    print_value("Gyrofrequency error vs exact omega_ce", (omega_theory - omega_ce)/omega_ce, "",
                "(Boris is slower)")
    print_value("Radius error vs exact Larmor radius", (radius_theory - radius_exact)/radius_exact, "",
                "(Boris orbit is larger)")

    if label == "large time step":
        x_large = x
        y_large = y
        xc_large = xc
        yc_large = yc


# ----------------------------------------------------------------------------
# Test B
# ----------------------------------------------------------------------------

dt = dt_baseline
n_steps = 20000
vx, vy, vz = u_drift, 0.0, 0.0      # start exactly at the drift velocity
max_dev_x = 0.0
max_dev_y = 0.0
for k in range(n_steps):
    vx, vy, vz = boris_push(vx, vy, vz, 0.0, E0, 0.0, B0, q_m, dt)
    max_dev_x = max(max_dev_x, abs(vx - u_drift))
    max_dev_y = max(max_dev_y, abs(vy))

print_title("TEST B: E x B DRIFT, ELECTRON STARTING AT THE DRIFT VELOCITY")
print_value("Steps", n_steps, "")
print_value("Max |vx - E0/B0| / (E0/B0)", max_dev_x/u_drift, "", "(round-off level expected)")
print_value("Max |vy| / (E0/B0)", max_dev_y/u_drift, "", "(round-off level expected)")


# ----------------------------------------------------------------------------
# Test C
# ----------------------------------------------------------------------------

dt = dt_baseline
n_periods = 200
n_steps = int(n_periods*2*np.pi/(omega_ce*dt))

x  = np.zeros(n_steps+1)
y  = np.zeros(n_steps+1)
vx = np.zeros(n_steps+1)
vy = np.zeros(n_steps+1)
vz = np.zeros(n_steps+1)          # electron starts at rest

for k in range(n_steps):
    vx[k+1], vy[k+1], vz[k+1] = boris_push(vx[k], vy[k], vz[k],
                                           0.0, E0, 0.0, B0, q_m, dt)
    x[k+1] = x[k] + vx[k+1]*dt
    y[k+1] = y[k] + vy[k+1]*dt

time = np.arange(n_steps+1)*dt

# Average velocity = slope of a straight-line fit of position vs time.
# np.polyfit(time, x, 1) fits x = slope*time + intercept and returns [slope, intercept].
drift_x = np.polyfit(time, x, 1)[0]
drift_y = np.polyfit(time, y, 1)[0]

print_title("TEST C: E x B DRIFT FROM REST (cycloid), baseline time step")
print_value("Gyrations simulated", n_periods, "")
print_compare("Mean velocity along x [m/s]", drift_x, u_drift, 1e-3)
print_value("Mean velocity along y (along E0)", drift_y, "m/s", "(should be ~0: no current along E)")
print_value("   as a fraction of E0/B0", drift_y/u_drift, "")


# ----------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------

# Figure 1: Boris orbit with the large time step vs the exact circle
angle = np.linspace(0, 2*np.pi, 400)
r_exact = v0/omega_ce
omega_large = 2 * np.arctan(omega_ce * dt_large / 2) / dt_large
r_boris = v0/omega_ce/np.cos(omega_large * dt_large / 2)

fig1, ax = plt.subplots(figsize=(6, 6))
ax.plot((xc_large + r_exact * np.cos(angle)) * 1e3, (yc_large + r_exact * np.sin(angle)) * 1e3,
        "k--", label="Exact Larmor orbit")
ax.plot((xc_large + r_boris * np.cos(angle)) * 1e3, (yc_large + r_boris * np.sin(angle)) * 1e3,
        ":", color="tab:blue", label="Circle predicted by Eq. (4-95)")
ax.plot(x_large[:300] * 1e3, y_large[:300] * 1e3, "o", ms=3, color="tab:blue",
        label="Boris positions (300 steps)")
ax.plot(x_large[:8] * 1e3, y_large[:8] * 1e3, "-", lw=1, color="tab:red",
        label="First 7 steps (one orbit is ~6.3 steps)")
ax.set_aspect("equal")
ax.set_xlabel("x (azimuthal) [mm]")
ax.set_ylabel("y (axial) [mm]")
ax.set_title(r"Gyration in pure B with a large step, $\omega_{ce}\Delta t = 1$")
ax.legend(loc="lower center", fontsize=8)
ax.grid(alpha=0.3)
fig1.tight_layout()
fig1.savefig(os.path.join(out_dir, "boris_gyration_large_dt.png"), dpi=150)

# Figure 2: E x B drift from rest, first 4 gyrations
n_show = int(4*2*np.pi/(omega_ce*dt))
fig2, ax = plt.subplots(2, 1, figsize=(8, 7))
ax[0].set_ylim(-0.45, 0.1)
ax[0].plot(x[:n_show]*1e3, y[:n_show]*1e3)
ax[0].plot(u_drift*time[:n_show]*1e3, 0*time[:n_show] + np.mean(y)*1e3, "k--",
           label="Guiding centre: moves along x at E0/B0, not along y")
ax[0].set_xlabel("x (azimuthal, E x B direction) [mm]")
ax[0].set_ylabel("y (axial, along E0) [mm]")
ax[0].set_title("Electron starting at rest in crossed E0 (along y) and B0 (along z)")
ax[0].legend(fontsize=8, loc="lower right")
ax[0].grid(alpha=0.3)

ax[1].plot(time[:n_show]*1e9, vx[:n_show]/1e3, label=r"$v_x$")
ax[1].plot(time[:n_show]*1e9, vy[:n_show]/1e3, label=r"$v_y$")
ax[1].axhline(u_drift/1e3, color="k", ls="--", lw=1, label="E0/B0")
ax[1].set_xlabel("Time [ns]")
ax[1].set_ylabel("Velocity [km/s]")
ax[1].legend()
ax[1].grid(alpha=0.3)
fig2.tight_layout()
fig2.savefig(os.path.join(out_dir, "boris_ExB_drift.png"), dpi=150)

print()
print(f"  Figures saved in {out_dir}")
plt.show()
