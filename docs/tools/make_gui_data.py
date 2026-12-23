"""Export the families of periodic orbits for the page and for the repository.

Reads the MATLAB v7.3 files written by the DC_*_family.m scripts (one per
family, in MOON/ and GANYMEDE/) and writes

    docs/data/index.json               systems and the list of families
    docs/data/<system>/<family>.json   one file per family, for the page
    data/<system>/<family>.csv         the same table, for everyone else

    python docs/tools/make_gui_data.py --mat-root path/to/folder/with/MOON/and/GANYMEDE

All quantities are in the non-dimensional units of the CR3BP: lengths in units
of the distance between the primaries, times in units of 1/n (one orbit of the
primaries takes 2*pi), barycentric rotating frame with the larger primary at
x = -mu and the smaller one at x = 1 - mu.
"""
import argparse
import csv
import json
import os

import h5py
import numpy as np

SYSTEMS = {
    "MOON": {
        "name": "Earth–Moon", "mu": 0.0121505856, "d_km": 384400.0,
        "tu_s": 375190.258663027, "r1_km": 6371.0, "r2_km": 1738.0,
        "primary": "Earth", "secondary": "Moon",
    },
    "GANYMEDE": {
        "name": "Jupiter–Ganymede", "mu": 7.804e-5, "d_km": 1070000.0,
        "tu_s": 6.165e5 / (2 * np.pi), "r1_km": 69911.0, "r2_km": 2634.1,
        "primary": "Jupiter", "secondary": "Ganymede",
    },
}

# (system, .mat file, variable prefix, id, name, group, Lagrange point)
FAMILIES = [
    ("MOON", "Lyapunov_family_L1", "Lyapunov", "lyapunov-l1", "Lyapunov L1", "Lyapunov", 1),
    ("MOON", "Lyapunov_family_L2", "Lyapunov", "lyapunov-l2", "Lyapunov L2", "Lyapunov", 2),
    ("MOON", "Lyapunov_family_L3", "Lyapunov", "lyapunov-l3", "Lyapunov L3", "Lyapunov", 3),
    ("MOON", "Halo_family_north_L1", "Halo", "halo-l1", "Halo L1 (northern)", "Halo", 1),
    ("MOON", "Halo_family_north_L2", "Halo", "halo-l2", "Halo L2 (northern)", "Halo", 2),
    ("MOON", "Halo_family_north_L3", "Halo", "halo-l3", "Halo L3 (northern)", "Halo", 3),
    ("MOON", "Axial_family_L1_NE", "Axial", "axial-l1", "Axial L1", "Axial", 1),
    ("MOON", "Axial_family_L2_NW", "Axial", "axial-l2", "Axial L2", "Axial", 2),
    ("MOON", "Axial_family_L3_NE", "Axial", "axial-l3", "Axial L3", "Axial", 3),
    ("MOON", "Vertical_family_L1", "Vertical", "vertical-l1", "Vertical L1", "Vertical", 1),
    ("MOON", "Vertical_family_L2", "Vertical", "vertical-l2", "Vertical L2", "Vertical", 2),
    ("MOON", "Vertical_family_L3", "Vertical", "vertical-l3", "Vertical L3", "Vertical", 3),
    ("MOON", "DRO_family", "DRO", "dro", "Distant retrograde (DRO)", "DRO", 0),
    ("MOON", "DPO_family", "DPO", "dpo", "Distant prograde (DPO)", "DPO", 0),
    ("MOON", "LPO_west_family", "LPO", "lpo-west", "Low prograde, western (LPO)", "LPO", 0),
    ("MOON", "LPO_east_family", "LPO", "lpo-east", "Low prograde, eastern (LPO)", "LPO", 0),
    ("GANYMEDE", "Lyapunov_family_L1", "Lyapunov", "lyapunov-l1", "Lyapunov L1", "Lyapunov", 1),
    ("GANYMEDE", "Lyapunov_family_L2", "Lyapunov", "lyapunov-l2", "Lyapunov L2", "Lyapunov", 2),
    ("GANYMEDE", "Halo_family_north_L1", "Halo", "halo-l1", "Halo L1 (northern)", "Halo", 1),
    ("GANYMEDE", "Halo_family_north_L2", "Halo", "halo-l2", "Halo L2 (northern)", "Halo", 2),
    ("GANYMEDE", "Axial_family_L1_NE", "Axial", "axial-l1", "Axial L1", "Axial", 1),
    ("GANYMEDE", "Axial_family_L2_NW", "Axial", "axial-l2", "Axial L2", "Axial", 2),
]

# Orbits of the .mat files that are left out, by their number along the family
# (counted from 1 after the empty preallocated rows are dropped). Found by
# propagating every orbit to half its period, where a symmetric periodic orbit
# must cross its plane (y = vx = vz = 0) or axis (y = z = vx = 0) of symmetry,
# and by looking for jumps in the initial state, C and T along each family.
EXCLUDE = {
    # the continuation stops converging near the end: the symmetry condition
    # fails by more than 1e-6 from orbit 612 on (the few that pass sit among them)
    ("MOON", "lyapunov-l1"): [(612, 623)],
    # from orbit 592 the corrector jumped to a different family: large
    # retrograde orbits around the Moon (C drops from 2.863 to 2.719)
    ("MOON", "lyapunov-l2"): [(592, 1000)],
    # 1969-1974 do not close (symmetry condition fails by 3.5e-6 to 0.13);
    # 1975-1980 are a different family, circling both primaries at r ~ 2
    ("MOON", "lyapunov-l3"): [(1969, 1980)],
    # the last orbit does not close (symmetry condition fails by 0.47)
    ("MOON", "axial-l1"): [(1113, 1113)],
    # the last two do not close to 1e-6 (2.8e-5 and 1.0e-4)
    ("MOON", "halo-l3"): [(299, 300)],
    # from orbit 934 the corrector jumped to a different family (T ~ 20,
    # orbits that circle the Earth too)
    ("MOON", "dpo"): [(934, 936)],
    # two stray orbits of other families; the DRO family resumes at 1156
    ("MOON", "dro"): [(1154, 1155)],
}

HEADER = ["orbit", "x0", "y0", "z0", "vx0", "vy0", "vz0", "jacobi", "period",
          "stab1", "stab2", "stab3", "alpha", "beta"]


def read_family(path, pre):
    """Arrays of one family, with one row per orbit (MATLAB stores them column-major).

    The stability indices are saved as complex numbers; like stab_plotter.m, only
    their real part is kept (alpha and beta determine the eigenvalues anyway).
    """
    with h5py.File(path, "r") as f:
        def get(k):
            a = f[f"{pre}_{k}"][()]
            if a.dtype.names and "real" in a.dtype.names:
                a = a["real"]
            return np.asarray(a, dtype=np.float64).T
        X0 = get("family").reshape(-1, 6)
        C = get("Jacobi").ravel()
        T = get("period").ravel()
        stab = get("stab").reshape(-1, 3)
        ab = get("alpha_beta").reshape(-1, 2)
    n = len(X0)
    assert len(C) == len(T) == len(stab) == len(ab) == n, path
    keep = ~((C == 0) & (T == 0))          # rows preallocated but never computed
    return X0[keep], C[keep], T[keep], stab[keep], ab[keep]


def sig(x, digits):
    return float(f"{x:.{digits}g}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mat-root", required=True, help="folder that holds MOON/ and GANYMEDE/")
    ap.add_argument("--docs", default=os.path.join(os.path.dirname(__file__), ".."), help="the page's folder")
    ap.add_argument("--csv", default=os.path.join(os.path.dirname(__file__), "..", "..", "data"), help="folder for the CSV tables")
    args = ap.parse_args()

    index = {"systems": {}, "families": []}
    for key, s in SYSTEMS.items():
        index["systems"][key] = dict(s)

    for system, stem, pre, fid, name, group, L in FAMILIES:
        X0, C, T, stab, ab = read_family(os.path.join(args.mat_root, system, stem + ".mat"), pre)
        keep = np.ones(len(C), bool)
        for a, b in EXCLUDE.get((system, fid), []):
            assert b <= len(C), (system, fid, a, b)
            keep[a - 1:b] = False
        X0, C, T, stab, ab = X0[keep], C[keep], T[keep], stab[keep], ab[keep]
        n = len(C)

        out = {
            "system": system, "id": fid, "name": name, "group": group, "L": L,
            "mu": SYSTEMS[system]["mu"], "n": n,
            "X0": [float(v) for v in X0.ravel()],          # shortest repr that round-trips
            "C": [float(v) for v in C],
            "T": [float(v) for v in T],
            "stab": [sig(v, 10) for v in stab.ravel()],
            "ab": [sig(v, 10) for v in ab.ravel()],
        }
        jdir = os.path.join(args.docs, "data", system.lower())
        os.makedirs(jdir, exist_ok=True)
        with open(os.path.join(jdir, fid + ".json"), "w") as f:
            json.dump(out, f, separators=(",", ":"))

        cdir = os.path.join(args.csv, system.lower())
        os.makedirs(cdir, exist_ok=True)
        with open(os.path.join(cdir, fid + ".csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(HEADER)
            for i in range(n):
                w.writerow([i + 1, *map(repr, map(float, X0[i])), repr(float(C[i])), repr(float(T[i])),
                            *map(repr, map(float, stab[i])), *map(repr, map(float, ab[i]))])

        index["families"].append({
            "system": system, "id": fid, "name": name, "group": group, "L": L, "n": n,
            "C": [float(C.min()), float(C.max())], "T": [float(T.min()), float(T.max())],
        })
        print(f"{system:9s} {fid:12s} {n:5d} orbits ({len(keep) - n} left out)")

    with open(os.path.join(args.docs, "data", "index.json"), "w") as f:
        json.dump(index, f, indent=1)


if __name__ == "__main__":
    main()
