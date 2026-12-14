#!/usr/bin/env python3
"""Generate VUMAT-PD impact inputs: steel sphere on a 6061-T6 plate (SI units).

Writes into --out:
  case.json             vumat-pd-impact-1 case read by vumat_pd_impact
  parameters.json       every material value with unit and provenance tag
  target.csv            plate nodes: id, x, y, z, volume, mass
  projectile.csv        sphere nodes (ids from 10000001)
  nset_fixed.txt        target nodes fixed in ux, uy, uz
  nset_rear.txt         rear-surface target nodes (history output)

Geometry: plate x,y in [-L/2, L/2], z in [-t, 0]; impact face z = 0.  y is the
holder's vertical axis: y_min (bottom), x_min and x_max are supported by
fixing the outermost node row through the thickness; y_max is free.
The sphere centre starts at (0, 0, R + gap) and moves along -z.

Material values are a literature candidate set (Lesuer 2000 / Steinberg) for
6061-T6 and a bilinear 440C set; replace them in AL / ST and regenerate.
Only the standard library is used.
"""

import argparse
import json
import math
from pathlib import Path

GIVEN = "reference SPH input deck"
LIT = "literature candidate (Lesuer / Steinberg)"
PD = "PD numerical choice"
DER = "derived"
CONF = GIVEN
SUPP = GIVEN

# ---------------------------------------------------------------- physics data
L, T_PLATE = 0.0508, 0.00635
R = 0.0025

AL = dict(rho0=2700.0, G=26.0e9, K=66.4e9, A=324e6, B=114e6, C=0.002, n=0.42, m=1.34,
          rate0=1.0, Tref=298.0, Tmelt=925.0, beta=0.9, Cp=896.0,
          C0=5386.0, S1=1.339, S2=0.0, S3=0.0, Gamma0=1.99, a=0.0,
          D=[-0.77, 1.45, -0.47, 0.0, 1.60], pmin_intact=-1.2e9, pmin_failed=0.0,
          efmin=1.0e-3)
ST_E, ST_NU = 204e9, 0.30
ST = dict(rho0=7620.0, E=ST_E, nu=ST_NU, G=ST_E / (2 * (1 + ST_NU)),
          K=ST_E / (3 * (1 - 2 * ST_NU)), sigy=1.90e9, Et=2.0e9,
          C0=4580.0, S1=1.48, Gamma0=1.93)
ST["Hp"] = ST_E * ST["Et"] / (ST_E - ST["Et"])


def target_props():
    a = AL
    return [1.0, a["G"], a["K"], a["A"], a["B"], a["C"], a["n"], a["m"], a["rate0"],
            a["Tref"], a["Tmelt"], a["rho0"], a["beta"], a["Cp"],
            a["C0"], a["S1"], a["S2"], a["S3"], a["Gamma0"], a["a"],
            *a["D"], a["pmin_intact"], a["pmin_failed"], a["efmin"], 1.0]


def projectile_props():
    s = ST
    p = [0.0] * 29
    p[0], p[1], p[2], p[3], p[4], p[11] = 2.0, s["G"], s["K"], s["sigy"], s["Hp"], s["rho0"]
    p[14], p[15], p[18] = s["C0"], s["S1"], s["Gamma0"]   # Mie-Gruneisen, S2=S3=a=0
    return p


TARGET_TABLE = [
    (1, "model_id", 1, "-", "JC + Mie-Gruneisen + JC damage"),
    (2, "G", AL["G"], "Pa", LIT), (3, "K (info only)", AL["K"], "Pa", LIT),
    (4, "A", AL["A"], "Pa", SUPP), (5, "B", AL["B"], "Pa", SUPP),
    (6, "C", AL["C"], "-", SUPP), (7, "n", AL["n"], "-", SUPP),
    (8, "m", AL["m"], "-", SUPP), (9, "rate0", AL["rate0"], "1/s", SUPP),
    (10, "Tref", AL["Tref"], "K", LIT), (11, "Tmelt", AL["Tmelt"], "K", LIT),
    (12, "rho0", AL["rho0"], "kg/m3", SUPP), (13, "beta_heat", AL["beta"], "-", LIT),
    (14, "Cp", AL["Cp"], "J/(kg K)", LIT),
    (15, "EOS C0", AL["C0"], "m/s", LIT), (16, "EOS S1", AL["S1"], "-", LIT),
    (17, "EOS S2", AL["S2"], "-", SUPP),
    (18, "EOS S3", AL["S3"], "-", SUPP),
    (19, "EOS Gamma0", AL["Gamma0"], "-", LIT),
    (20, "EOS a", AL["a"], "-", SUPP),
    (21, "D1", AL["D"][0], "-", LIT), (22, "D2", AL["D"][1], "-", LIT),
    (23, "D3", AL["D"][2], "-", LIT + "; sign for eta = sigma_m/q (tension +)"),
    (24, "D4", AL["D"][3], "-", LIT), (25, "D5", AL["D"][4], "-", LIT),
    (26, "pmin intact", AL["pmin_intact"], "Pa", SUPP + " (MAT_015 PC, SPALL=1)"),
    (27, "pmin failed", AL["pmin_failed"], "Pa", "IEROD=3 analogue: no tension after failure"),
    (28, "efmin", AL["efmin"], "-", "assumed, pending deck"),
    (29, "damage on", 1, "-", CONF),
]
PROJ_TABLE = [
    (1, "model_id", 2, "-", "bilinear isotropic J2 (MAT_003, BETA=1)"),
    (2, "G", ST["G"], "Pa", DER + " from E, nu"), (3, "K", ST["K"], "Pa", DER + " from E, nu"),
    (4, "sigma_y", ST["sigy"], "Pa", SUPP),
    (5, "Hp", ST["Hp"], "Pa", DER + " Hp = E*Et/(E-Et), Et = 2e9 supplied"),
    (12, "rho0", ST["rho0"], "kg/m3", SUPP),
    (15, "EOS C0", ST["C0"], "m/s", SUPP), (16, "EOS S1", ST["S1"], "-", SUPP),
    (19, "EOS Gamma0", ST["Gamma0"], "-", SUPP),
]


def build(dx, gap, L, T_PLATE, R):
    nx = round(L / dx)
    nz = round(T_PLATE / dx)
    if abs(nx * dx - L) > 1e-9 or abs(nz * dx - T_PLATE) > 1e-9:
        raise SystemExit(f"dx={dx} does not divide plate {L} x {T_PLATE}")
    vol = dx ** 3
    target, fixed, rear = [], [], []
    nid = 0
    for k in range(nz):
        z = -(k + 0.5) * dx
        for j in range(nx):
            y = -L / 2 + (j + 0.5) * dx
            for i in range(nx):
                x = -L / 2 + (i + 0.5) * dx
                nid += 1
                target.append((nid, x, y, z, vol, vol * AL["rho0"]))
                if i == 0 or i == nx - 1 or j == 0:
                    fixed.append(nid)
                if k == nz - 1:
                    rear.append(nid)
    zc = R + gap
    m = math.ceil(R / dx) + 1
    pts = []
    for k in range(-m, m):
        for j in range(-m, m):
            for i in range(-m, m):
                p = ((i + 0.5) * dx, (j + 0.5) * dx, (k + 0.5) * dx)
                if p[0] ** 2 + p[1] ** 2 + p[2] ** 2 <= R * R:
                    pts.append(p)
    vsph = 4.0 / 3.0 * math.pi * R ** 3
    vp = vsph / len(pts)
    proj = []
    base = 10_000_000
    for n, p in enumerate(pts, 1):
        proj.append((base + n, p[0], p[1], p[2] + zc, vp, vp * ST["rho0"]))
    return nx, nz, target, fixed, rear, proj, zc


def write_nodes(path, rows):
    with path.open("w") as f:
        f.write("# id, x_m, y_m, z_m, volume_m3, mass_kg\n")
        for r in rows:
            f.write(f"{r[0]},{r[1]:.9e},{r[2]:.9e},{r[3]:.9e},{r[4]:.9e},{r[5]:.9e}\n")


def write_set(path, ids, title):
    with path.open("w") as f:
        f.write(f"# {title}; {len(ids)} target node ids\n")
        for a in range(0, len(ids), 10):
            f.write(",".join(str(v) for v in ids[a:a + 10]) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--dx", type=float, default=0.3175e-3, help="node spacing, m")
    ap.add_argument("--m-ratio", type=float, default=3.015, help="horizon / dx")
    ap.add_argument("--plate", type=float, default=L, help="plate edge length, m")
    ap.add_argument("--thickness", type=float, default=T_PLATE, help="plate thickness, m")
    ap.add_argument("--diameter", type=float, default=2 * R, help="sphere diameter, m")
    ap.add_argument("--velocity", type=float, default=1650.0, help="impact speed, m/s")
    ap.add_argument("--gap", type=float, default=0.0, help="initial surface gap, m")
    ap.add_argument("--t-end", type=float, default=25e-6)
    ap.add_argument("--field-interval", type=float, default=1e-7)
    ap.add_argument("--history-interval", type=float, default=1e-8)
    ap.add_argument("--name", default="sphere_plate_impact")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    nx, nz, target, fixed, rear, proj, zc = build(a.dx, a.gap, a.plate, a.thickness, a.diameter / 2)
    write_nodes(a.out / "target.csv", target)
    write_nodes(a.out / "projectile.csv", proj)
    write_set(a.out / "nset_fixed.txt", fixed,
              "outermost rows on x_min, x_max, y_min edges, full thickness; ux=uy=uz=0")
    write_set(a.out / "nset_rear.txt", rear, "rear surface layer (z = -t + dx/2)")

    c_al = AL["C0"]
    c_st = math.sqrt((ST["K"] + 4.0 / 3.0 * ST["G"]) / ST["rho0"])
    dt = 0.2 * a.dx / max(c_al, c_st)
    k_al = AL["rho0"] * AL["C0"] ** 2
    state_index = {"eqps": 2, "temperature": 3, "damage": 4, "failed": 5, "pressure": 7, "mises": 10}
    case = {
        "schema": "vumat-pd-impact-1", "name": a.name, "units": "SI", "output_directory": "output",
        "pd": {"dx": a.dx, "horizon": a.m_ratio * a.dx, "stabilization": "bond_based",
               "hourglass_coefficient": 0.05,
               "bulk_viscosity_q1": 1.5, "bulk_viscosity_q2": 0.06,
               "bond_failure_stretch": 0.05, "bond_max_stretch": 1.0, "min_intact_bonds": 12,
               "contact_radius": 0.9 * a.dx, "contact_coefficient": 15.0, "contact_bulk_modulus": k_al},
        "time": {"t_end": a.t_end, "dt_safety_factor": 0.25, "history_interval": a.history_interval,
                 "field_interval": a.field_interval},
        "bodies": [
            {"name": "target", "nodes": "target.csv", "fixed_set": "nset_fixed.txt", "rear_set": "nset_rear.txt",
             "initial_velocity": [0.0, 0.0, 0.0], "bulk_modulus": k_al, "sound_speed": c_al,
             "material": {"plugin": "jc_eos_impact_plugin.so", "nstatev": 11, "density": AL["rho0"],
                          "reference_temperature": AL["Tref"], "props": target_props(),
                          "state_index": state_index}},
            {"name": "projectile", "nodes": "projectile.csv",
             "initial_velocity": [0.0, 0.0, -a.velocity], "bulk_modulus": ST["K"], "sound_speed": c_st,
             "material": {"plugin": "jc_eos_impact_plugin.so", "nstatev": 11, "density": ST["rho0"],
                          "reference_temperature": AL["Tref"], "props": projectile_props(),
                          "state_index": {"eqps": 2, "pressure": 7, "mises": 10}}},
        ],
    }
    (a.out / "case.json").write_text(json.dumps(case, indent=2) + "\n")
    tab = lambda rows: [dict(zip(["index", "name", "value", "unit", "source"], r)) for r in rows]
    params = {
        "target_props": tab(TARGET_TABLE), "projectile_props": tab(PROJ_TABLE),
        "pd_controls_source": PD,
        "notes": {"triaxiality": "eta = sigma_mean / q, tension positive; D3 sign follows this",
                  "rate": "effective TOTAL strain rate sqrt(2/3 d:d) (LS-DYNA MAT015 VP=0 analogue)",
                  "post_failure": "deviatoric stress zero, EOS pressure kept, tension cut at pmin_failed",
                  "projectile_mass_kg": sum(r[5] for r in proj)},
    }
    (a.out / "parameters.json").write_text(json.dumps(params, indent=2) + "\n")
    print(f"dx={a.dx*1e3:.4f} mm  target={len(target)}  projectile={len(proj)}  fixed={len(fixed)}  "
          f"rear={len(rear)}  m_proj={sum(r[5] for r in proj)*1e3:.4f} g  dt={dt:.3e} s  "
          f"steps={math.ceil(a.t_end/dt)}")


if __name__ == "__main__":
    main()
