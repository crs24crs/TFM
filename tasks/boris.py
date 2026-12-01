# ============================================================================
#
# The Boris integrator for ONE particle.
#
# The velocity update is split in three parts.
#   1. Half of the contribution from the electric field
#   2. A rotation of the v vector by the magnetic field
#   3. The other half of the contribution from the electric field
#
# The magnetic field does not change a particle's energy (or velocity), only direction.
#
# Axes: x azimuthal (simulated), y axial (E0), z radial (B0).
#
# ============================================================================


def boris_push(vx, vy, vz, Ex, Ey, Ez, Bz, q_m, dt):
    """
    One Boris velocity update for one particle.

    Inputs
        vx, vy, vz : velocity at the half step t^(n-1/2)        [m/s]
        Ex, Ey, Ez : electric field at the particle at t^n       [V/m]
        Bz         : magnetic field at the particle (along z)    [T]
        q_m        : charge-to-mass ratio q/m (negative for electrons) [C/kg]
        dt         : time step                                   [s]

    Returns
        the velocity vector at the next half step t^(n+1/2), as three numbers.
    """

    # 1) First half of the electric field contribution (Eq. 4-99)
    #    v1 = v^(n-1/2) + (q/m) E dt/2
    v1x = vx + q_m*Ex*dt/2
    v1y = vy + q_m*Ey*dt/2
    v1z = vz + q_m*Ez*dt/2

    # 2) Magnetic rotation (Eqs. 4-103 and 4-102)
    #    t = Omega*dt/2, with Omega = (q/m) B (or gyrofrequency).
    #    For an electron q/m < 0, so t < 0: it rotates the opposite way to an ion.
    t = q_m*Bz*dt/2
    s = 2*t/(1 + t*t)

    #    v3 = v1 + v1 x (Omega dt/2).   With Omega along z:  v1 x z = (v1y, -v1x, 0)
    v3x = v1x + v1y*t
    v3y = v1y - v1x*t

    #    v2 = v1 + s * (v3 x z)
    v2x = v1x + v3y*s
    v2y = v1y - v3x*s
    v2z = v1z

    # 3) Second half of the electric field contribution (Eq. 4-101)
    #    v^(n+1/2) = v2 + (q/m) E dt/2
    new_vx = v2x + q_m*Ex*dt/2
    new_vy = v2y + q_m*Ey*dt/2
    new_vz = v2z + q_m*Ez*dt/2

    return new_vx, new_vy, new_vz
