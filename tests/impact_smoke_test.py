"""End-to-end smoke test of vumat_pd_impact on a small sphere-on-plate case.

Checks normal termination, finite output, the projectile slowing down, the
target picking up momentum, and the energy balance (kinetic + internal +
artificial viscosity + hourglass + contact) staying within 5 %.  This is a
regression check of the host, not a validation of the impact physics.
Usage: python impact_smoke_test.py <vumat_pd_impact> <make_impact_inputs.py>
"""

import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def main(exe, generator):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, generator, "--out", tmp, "--dx", "0.3175e-3", "--plate", "6.35e-3",
                        "--thickness", "2.54e-3", "--diameter", "2e-3", "--velocity", "500",
                        "--t-end", "1.5e-6", "--field-interval", "0", "--history-interval", "1e-7"],
                       check=True, stdout=subprocess.DEVNULL)
        run = subprocess.run([exe, str(Path(tmp) / "case.json")], capture_output=True, text=True)
        print(run.stdout[-300:], run.stderr[-500:])
        if run.returncode != 0 or "Normal termination" not in run.stdout:
            print("FAIL: solver did not terminate normally")
            return 1
        rows = list(csv.DictReader(open(Path(tmp) / "output" / "history.csv")))
    last = {k: float(v) for k, v in rows[-1].items()}
    failures = []
    if not all(math.isfinite(v) for v in last.values()):
        failures.append("non-finite history values")
    if not (-480 < last["projectile_vz_mean_m_per_s"] < -100):
        failures.append(f"projectile vz {last['projectile_vz_mean_m_per_s']}")
    if not last["target_pz_kg_m_per_s"] < 0:
        failures.append("target gained no -z momentum")
    worst = max(abs(float(r["energy_error_rel"])) for r in rows)
    if worst > 0.05:
        failures.append(f"energy error {worst:.3f}")
    print(f"vz={last['projectile_vz_mean_m_per_s']:.1f} m/s  worst energy error={worst:.4f}")
    for f in failures:
        print("FAIL:", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
