"""1D fin estimate of end-cover heating in the 400 Ah blade cell.

Used only to choose how to represent the missing paper cover heat source
(q = I^2 R_cover, R_cover not published) in the Phase 2 3D model.
Not part of the CFD result.
"""
import numpy as np

L = 0.96
H = 0.122
T = 0.027
A = T * H
k = 2.0
h = 13.0
rho = 3340.0
cp = 1050.0
# convective perimeter per unit X: two large faces (2H) + top/bottom edges (2T)
Pduct = 2 * H + 2 * T
m = np.sqrt(h * Pduct / (k * A))
print(f"A={A:.5f} m2, Pduct={Pduct:.3f} m, m={m:.2f} 1/m, 1/m={1000/m:.1f} mm")

dx = 0.001
N = int(round(0.48 / dx))
n = N + 1
x = np.arange(n) * dx


def steady(Pc, Le):
    """Steady response (K) for total power Pc [W] per end in 0<=x<=Le, x=0 insulated."""
    q = Pc / (A * Le)
    M = np.zeros((n, n))
    rhs = np.zeros(n)
    kA = k * A
    for i in range(1, N):
        M[i, i - 1] = -kA / dx
        M[i, i] = 2 * kA / dx + h * Pduct * dx
        M[i, i + 1] = -kA / dx
        rhs[i] = (q if x[i] < Le else 0.0) * A * dx
    # x = 0 insulated (end face area small vs large faces)
    M[0, 0] = kA / dx + h * Pduct * dx / 2
    M[0, 1] = -kA / dx
    rhs[0] = (q if x[0] < Le else 0.0) * A * dx / 2
    # x = 0.48 symmetry
    M[N, N - 1] = -2 * kA / dx
    M[N, N] = 2 * kA / dx + h * Pduct * dx
    rhs[N] = (q if x[N] < Le else 0.0) * A * dx
    return np.linalg.solve(M, rhs)


for Le in (0.060, 0.020, 0.010, 0.003):
    th = steady(1.0, Le)
    vals = [np.interp(xx, x, th) for xx in (0.06, 0.27, 0.48)]
    # full-length mean = half mean by symmetry
    mean = np.trapezoid(th, x) / x[-1]
    print(f"Le={Le*1000:5.1f} mm per 1 W/end: "
          f"T(60)={vals[0]:.3f} T(270)={vals[1]:.3f} T(480)={vals[2]:.3f} "
          f"mean={mean:.3f} K ; T1-T3={vals[0]-vals[2]:+.3f}")

# Time lag for constant per-end power: approximate single lumped factor
# tau = rho cp V / (h A_surf), with A_surf = 2*(L*H + L*T + H*T)
As = 2 * (L * H + L * T + H * T)
tau = rho * cp * (L * H * T) / (h * As)
print(f"As={As:.4f} m2, lumped tau={tau:.0f} s, 1-exp(-7200/tau)={1-np.exp(-7200/tau):.3f}")
