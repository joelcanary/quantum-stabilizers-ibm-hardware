"""Re-analysis of the 12 ibm_kingston jobs against the calibration that IBM
displayed at the start of each job (data/hardware/calibration/).

Everything here is read from data files in this repository; nothing is
submitted to any backend. Observed quantities are exact fractions of the
raw counts. Model quantities are floats built from IBM's published error
rates.

Bit order: Qiskit bitstrings are little-endian, so the character at
position -1-i of a counts key is the classical bit meas[i]. In every job
meas[i] is the measurement of the i-th entry of physical_qubits.

Run:  python experiments/recalibrated_analysis.py
"""
import json
import os
from fractions import Fraction
from math import prod

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HW = os.path.join(RAIZ, "data", "hardware")
CAL = json.load(open(os.path.join(HW, "calibration", "ibm_kingston_2026-07-29.json"), encoding="utf-8"))
INDEX = json.load(open(os.path.join(HW, "index.json"), encoding="utf-8"))
COUNTS = {j["job_id"]: json.load(open(os.path.join(HW, j["file"]), encoding="utf-8")) for j in INDEX["jobs"]}
CHIP_MEDIAN_READOUT = CAL["snapshots"]["D"]["chip"]["median_readout_error"]


def _snapshot(job):
    return CAL["snapshots"][job["calibration_snapshot"]]


def _qubit(job, q):
    return _snapshot(job)["qubits"][str(q)]


def bit(key, i):
    """Classical bit meas[i] of a counts key (little-endian)."""
    return int(key[-1 - i])


def naive_model(job, readout_override=None):
    """The paper's naive model: product of (1 - published error) over every
    sx gate, every CZ and every readout of the transpiled circuit, as if
    each error always flipped the measured outcome. readout_override maps
    physical qubit -> readout error to use instead of the published one."""
    readout_override = readout_override or {}
    g = job["transpiled_gates"]
    p = 1.0
    for q, k in g["sx"].items():
        p *= (1 - _qubit(job, q)["sx"]) ** k
    for pair in g["cz"]:
        p *= 1 - _snapshot(job)["cz"][pair]
    for q in job["physical_qubits"]:
        p *= 1 - readout_override.get(q, _qubit(job, q)["readout"])
    return p


def ghz_survival(job):
    """Observed P(0^n) + P(1^n), exact."""
    c = COUNTS[job["job_id"]]
    n = len(job["physical_qubits"])
    return Fraction(c["counts"].get("0" * n, 0) + c["counts"].get("1" * n, 0), c["shots"])


def ghz_single_flips(job):
    """For each classical bit i: shots in which bit i alone disagrees with
    all the others, over all shots (exact). For n = 3 'alone' is the only
    way a single bit can disagree; for larger n it ignores multi-bit
    errors, which are counted separately."""
    c = COUNTS[job["job_id"]]
    n = len(job["physical_qubits"])
    single = [0] * n
    multi = 0
    for key, k in c["counts"].items():
        ones = key.count("1")
        if ones in (0, n):
            continue
        if ones == 1 or ones == n - 1:
            minority = "1" if ones == 1 else "0"
            i = [b for b in range(n) if key[-1 - b] == minority][0]
            single[i] += k
        else:
            multi += k
    return [Fraction(s, c["shots"]) for s in single], Fraction(multi, c["shots"])


def ghz_one_to_zero(job, i):
    """Among shots whose other n-1 bits are all 1, the fraction with bit i
    read as 0, as (count, total) so the raw numbers stay visible. An upper
    bound on the 1 -> 0 readout error of bit i: gate errors that flip only
    bit i are counted here too."""
    c = COUNTS[job["job_id"]]
    n = len(job["physical_qubits"])
    num = den = 0
    for key, k in c["counts"].items():
        if all(bit(key, b) == 1 for b in range(n) if b != i):
            den += k
            num += k if bit(key, i) == 0 else 0
    return num, den


def stabilizer_expectation(job_id):
    """<K> from the counts: product of (-1)^bit over the support (exact)."""
    c = COUNTS[job_id]
    sup = [int(q) for q in c["generator_support"]]
    tot = sum((-1) ** sum(bit(key, i) for i in sup) * k for key, k in c["counts"].items())
    return Fraction(tot, c["shots"])


def readout_only_bound(job, support):
    """Upper bound on <K> if readout were the only error: a symmetric flip
    with probability e on each measured bit multiplies <K> by (1 - 2e).
    Uses the mean of P(0|1) and P(1|0) for e."""
    return prod(1 - (_qubit(job, q)["p0_given1"] + _qubit(job, q)["p1_given0"]) for q in support)


def main():
    jobs = CAL["jobs"]
    ghz = [j for j in jobs if j["circuit"].startswith("GHZ")]
    clus = [j for j in jobs if j["circuit"].startswith("cluster")]

    print("Layout: every job measured meas[i] on physical_qubits[i]:",
          all(j["measure_map"] == {f"meas[{i}]": q for i, q in enumerate(j["physical_qubits"])} for j in jobs))
    print()
    print("GHZ survival P(0^n)+P(1^n): measured vs naive model (job's own calibration)")
    print(f"{'circuit':16} {'job':22} {'cal':5} {'measured':>9} {'naive':>8} {'naive, q1 at chip median':>25}")
    for j in ghz:
        q1 = {1: CHIP_MEDIAN_READOUT} if 1 in j["physical_qubits"] else {}
        print(f"{j['circuit']:16} {j['job_id']:22} {j['calibration_snapshot']:5} {float(ghz_survival(j)):9.4f} "
              f"{naive_model(j):7.5f} {naive_model(j, q1):25.4f}")
    print()
    print("Single-bit disagreements per bit (%), and multi-bit (%)")
    for j in ghz:
        s, m = ghz_single_flips(j)
        print(f"{j['circuit']:16} {j['job_id']:22} " + " ".join(f"{100*float(x):5.2f}" for x in s) + f"   multi {100*float(m):5.2f}")
    print()
    print("Qubit 1, readout 1->0: published P(meas0|prep1) vs observed in GHZ runs")
    for j in ghz:
        if 1 in j["physical_qubits"]:
            i = j["physical_qubits"].index(1)
            num, den = ghz_one_to_zero(j, i)
            print(f"{j['circuit']:16} {j['job_id']:22} published {_qubit(j, 1)['p0_given1']:.4f}   observed "
                  f"{num}/{den} = {num/den:.4f}")
    print()
    print("Cluster stabilizers: measured <K> vs readout-only upper bound")
    for j in clus:
        c = COUNTS[j["job_id"]]
        sup = [int(q) for q in c["generator_support"]]
        k = stabilizer_expectation(j["job_id"])
        assert k == Fraction(c["measured"]["<K>"]), (j["job_id"], k)
        print(f"{j['circuit']:16} {j['job_id']:22} support {sup}  measured {float(k):.4f}  bound {readout_only_bound(j, sup):.4f}")


if __name__ == "__main__":
    main()
