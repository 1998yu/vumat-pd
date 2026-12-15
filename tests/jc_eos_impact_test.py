"""Material-point checks for materials/impact/JcEosImpact.f90 (SI units).

Each check drives one material point through the C bridge and compares the
plugin output with an independent Python calculation.  Usage:
    python jc_eos_impact_test.py path/to/jc_eos_impact_plugin.so
"""

import ctypes as ct
import math
import sys

NSTATEV = 11
# Target: 6061-T6 candidate set used by examples/impact (see docs/impact.md).
TARGET = [1.0, 26e9, 66.4e9, 324e6, 114e6, 0.002, 0.42, 1.34, 1.0, 294.0, 925.0, 2700.0,
          0.9, 896.0, 5386.0, 1.339, 0.0, 0.0, 1.99, 0.48,
          -0.77, 1.45, -0.47, 0.0, 1.60, -1.0e9, 0.0, 1.0e-3, 1.0]
E, NU = 204e9, 0.30
PROJ = [0.0] * 29
PROJ[0:5] = [2.0, E / (2 * (1 + NU)), E / (3 * (1 - 2 * NU)), 1.9e9, E * 2e9 / (E - 2e9)]
PROJ[11] = 7620.0
FAIL = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  ({detail})" if detail else ""))
    if not ok:
        FAIL.append(name)


class Point:
    def __init__(self, lib, props):
        self.fn = lib.vumat_adapter_call
        self.fn.restype = None
        self.props = props
        self.state = [0.0] * NSTATEV
        self.stress = [0.0] * 6
        self.e = 0.0
        self.inel = 0.0
        self.T = 294.0
        self.F = [1.0, 1.0, 1.0, 0, 0, 0, 0, 0, 0]

    def step(self, de, j_new, dt):
        arr = lambda v: (ct.c_double * len(v))(*v)
        ints = [ct.c_int(v) for v in [1, 3, 3, NSTATEV, 1, len(self.props), 0]]
        times = [ct.c_double(v) for v in [0.0, 0.0, dt]]
        name = (ct.c_char * 80).from_buffer_copy(b"TEST".ljust(80))
        c = j_new ** (1.0 / 3.0)
        f_new = [c, c, c, 0, 0, 0, 0, 0, 0]
        outs = [arr([0.0] * n) for n in [1, 6, 9, 1, 6, NSTATEV, 1, 1]]
        outs[2] = arr(f_new)  # defgradNew is an input in the VUMAT contract
        ins = [arr([0, 0, 0]), arr([1e-3]), arr(self.props), arr([self.props[11]]), arr(de),
               arr([0, 0, 0]), arr([self.T]), arr([1, 1, 1, 0, 0, 0]), arr(self.F), arr([0]),
               arr(self.stress), arr(self.state), arr([self.e]), arr([self.inel])]
        self.fn(*([ct.byref(v) for v in ints + times] + [name] + ins + outs))
        self.T = outs[0][0]
        self.stress = list(outs[4])
        self.state = list(outs[5])
        self.e = outs[6][0]
        self.inel = outs[7][0]
        self.F = f_new

    @property
    def p(self):
        return -sum(self.stress[:3]) / 3.0

    @property
    def q(self):
        s = self.stress[:]
        p = self.p
        s[0] += p
        s[1] += p
        s[2] += p
        return math.sqrt(1.5 * (s[0] ** 2 + s[1] ** 2 + s[2] ** 2 + 2 * (s[3] ** 2 + s[4] ** 2 + s[5] ** 2)))


def mg_pressure(j, e, pr):
    rho0, c0, s1, s2, s3, g0, a = pr[11], pr[14], pr[15], pr[16], pr[17], pr[18], pr[19]
    mu = 1.0 / j - 1.0
    if mu > 0:
        num = rho0 * c0 ** 2 * mu * (1 + (1 - g0 / 2) * mu - a / 2 * mu ** 2)
        den = (1 - (s1 - 1) * mu - s2 * mu ** 2 / (mu + 1) - s3 * mu ** 3 / (mu + 1) ** 2) ** 2
        ph = num / den
    else:
        ph = rho0 * c0 ** 2 * mu
    return ph + (g0 + a * mu) * rho0 * e


def jc_yield(pr, ep, rate, T):
    tstar = min(1.0, max(0.0, (T - pr[9]) / (pr[10] - pr[9])))
    return (pr[3] + pr[4] * ep ** pr[6]) * (1 + pr[5] * math.log(max(rate / pr[8], 1.0))) * (1 - tstar ** pr[7])


def main(path):
    lib = ct.CDLL(path)

    # 1. First non-zero increment is integrated (elastic shear).
    pt = Point(lib, TARGET)
    pt.step([0, 0, 0, 0, 0, 1e-5], 1.0, 1e-8)
    check("first increment elastic shear", math.isclose(pt.stress[5], 2 * TARGET[1] * 1e-5, rel_tol=1e-12),
          f"s12={pt.stress[5]:.6e}")

    # 2. Isentropic hydrostatic compression to J=0.85: pressure and energy vs RK4 of de/dJ = -p/rho0.
    pt = Point(lib, TARGET)
    n, j = 2000, 1.0
    for k in range(n):
        j1 = 1.0 - 0.15 * (k + 1) / n
        pt.step([math.log(j1 / j) / 3] * 3 + [0, 0, 0], j1, 1e-8)
        j = j1
    e_ref, jj, h = 0.0, 1.0, -0.15 / 20000
    f = lambda J, e: -mg_pressure(J, e, TARGET) / TARGET[11]
    for _ in range(20000):
        k1 = f(jj, e_ref); k2 = f(jj + h / 2, e_ref + h / 2 * k1)
        k3 = f(jj + h / 2, e_ref + h / 2 * k2); k4 = f(jj + h, e_ref + h * k3)
        e_ref += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); jj += h
    p_ref = mg_pressure(0.85, e_ref, TARGET)
    check("MG isentrope pressure", math.isclose(pt.p, p_ref, rel_tol=2e-3), f"p={pt.p:.5e} ref={p_ref:.5e}")
    check("MG isentrope energy", math.isclose(pt.e, e_ref, rel_tol=5e-3), f"e={pt.e:.5e} ref={e_ref:.5e}")
    check("no deviatoric stress under hydrostatic path", pt.q < 1e-3 * pt.p, f"q={pt.q:.3e}")

    # 3. Plastic shear at a fixed total strain rate: JC yield, VP=0 rate, adiabatic heating.
    pt = Point(lib, TARGET)
    dt, gdot = 1e-8, 2e5  # engineering shear rate 1/s
    de12 = 0.5 * gdot * dt
    for _ in range(6000):
        pt.step([0, 0, 0, 0, 0, de12], 1.0, dt)
    rate = math.sqrt(2.0 / 3.0 * 2 * de12 ** 2) / dt
    ep, T = pt.state[1], pt.state[2]
    check("effective total strain rate", math.isclose(pt.state[8], rate, rel_tol=1e-10), f"{pt.state[8]:.6e}")
    y = jc_yield(TARGET, ep, rate, T)
    check("JC yield on flow surface", math.isclose(pt.q, y, rel_tol=5e-3), f"q={pt.q:.5e} JC={y:.5e}")
    dT = TARGET[12] * pt.inel / TARGET[13]
    check("adiabatic temperature rise", math.isclose(T - 294.0, dT, rel_tol=1e-3), f"dT={T-294:.3f} K ref={dT:.3f}")
    check("thermal softening active (no yield floor)",
          pt.q < jc_yield(TARGET, ep, rate, 294.0) * 0.999, f"T={T:.1f} K")
    check("plastic work below total deviatoric work", 0 < pt.inel * TARGET[11] <= pt.e * TARGET[11] * 1.0001)

    # 4. JC failure under shear and the post-failure response.  Gamma0 = a = 0
    # isolates the damage law: with Gamma > 0 an isochoric (J=1) heating path
    # builds a large thermal pressure, eta << 0, and failure is suppressed.
    nogamma = TARGET[:]
    nogamma[18] = nogamma[19] = 0.0
    pt = Point(lib, nogamma)
    failed_at = None
    for k in range(200000):
        pt.step([0, 0, 0, 0, 0, de12], 1.0, dt)
        if pt.state[4] >= 1:
            failed_at = pt.state[1]
            break
    d0 = TARGET[20] + TARGET[21]
    check("JC failure reached in shear", failed_at is not None and d0 < failed_at < d0 * (1 + TARGET[24]),
          f"eqps at failure={failed_at}")
    check("deviatoric stress zero after failure", pt.q == 0.0)
    e0 = pt.e
    pt.step([math.log(0.98) / 3] * 3 + [0, 0, 0], 0.98, dt)
    check("EOS pressure retained after failure (compression)", pt.p > 1e9 and pt.q == 0.0, f"p={pt.p:.3e}")
    pt2 = Point(lib, nogamma)
    pt2.state, pt2.stress, pt2.e, pt2.F = pt.state[:], [0.0] * 6, e0, [1, 1, 1, 0, 0, 0, 0, 0, 0]
    pt2.step([math.log(1.02) / 3] * 3 + [0, 0, 0], 1.02, dt)
    check("no tension after failure", pt2.p >= 0.0, f"p={pt2.p:.3e}")

    # 5. Projectile: bilinear isotropic hardening.
    pt = Point(lib, PROJ)
    for _ in range(4000):
        pt.step([0, 0, 0, 0, 0, de12], 1.0, dt)
    y = PROJ[3] + PROJ[4] * pt.state[1]
    check("projectile bilinear hardening", pt.state[1] > 0 and math.isclose(pt.q, y, rel_tol=1e-9),
          f"q={pt.q:.6e} y={y:.6e}")

    # 6. Projectile with the optional Mie-Gruneisen EOS (C0 > 0): pressure follows
    #    the EOS with the integrated energy, and there is no tension cutoff.
    proj_eos = PROJ[:]
    proj_eos[14], proj_eos[15], proj_eos[18] = 4580.0, 1.48, 1.93
    pt = Point(lib, proj_eos)
    j = 1.0
    for _ in range(40):
        j_new = j * 0.995
        pt.step([math.log(j_new / j) / 3] * 3 + [0, 0, 0], j_new, dt)
        j = j_new
    p_ref = mg_pressure(pt.state[10], pt.e, proj_eos)
    check("projectile Mie-Gruneisen pressure (compression)", math.isclose(pt.p, p_ref, rel_tol=1e-9),
          f"p={pt.p:.6e} ref={p_ref:.6e}")
    k_ln = -PROJ[2] * math.log(pt.state[10])
    check("projectile EOS differs from -K ln J", abs(pt.p - k_ln) > 1e-3 * abs(k_ln),
          f"EOS {pt.p:.4e} vs K ln J {k_ln:.4e}")
    pt = Point(lib, proj_eos)
    pt.step([math.log(1.05) / 3] * 3 + [0, 0, 0], 1.05, dt)
    p_ref = mg_pressure(pt.state[10], pt.e, proj_eos)
    check("projectile EOS in tension, no cutoff", pt.p < -1.2e9 and math.isclose(pt.p, p_ref, rel_tol=1e-9),
          f"p={pt.p:.4e}")

    print(f"{len(FAIL)} failed")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
