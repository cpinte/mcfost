#!/usr/bin/env python3
"""Writes pressure_broadening.dat for mcfost -pressure_broadening from the HITRAN database.

For each line: frequency [GHz], gamma_H2 [cm^-1 atm^-1], n_H2, gamma_He [cm^-1 atm^-1], n_He
(HWHM per unit pressure at T_ref = 296 K and temperature exponent, for broadening by H2 and He).
mcfost matches the ray-traced transitions to these lines by frequency (within 1e-5).

Requires the HITRAN Application Programming Interface: pip install hitran-api
HITRAN citation policy (hitran.org/citepolicy): cite the edition of the database used
(HITRAN2024: Gordon et al. 2026, JQSRT 353, 109807) and, preferably, the original sources of
the H2/He broadening parameters (references of each parameter on hitran.org).

Usage: python3 hitran_pressure_broadening.py [-o pressure_broadening.dat] [--numax 200]
"""
import argparse, os, tempfile
from datetime import date
import hapi

# HITRAN molecule id, isotopologue id, label
SPECIES = [(5, 1, "12C16O"), (5, 2, "13C16O"), (5, 3, "12C18O"), (5, 4, "12C17O"),
           (5, 5, "13C18O"), (5, 6, "13C17O")]
CM1_TO_GHZ = 29.9792458

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--output", default="pressure_broadening.dat")
    ap.add_argument("--numin", type=float, default=0.0, help="min wavenumber [cm^-1]")
    ap.add_argument("--numax", type=float, default=200.0, help="max wavenumber [cm^-1] (pure rotation: 200)")
    args = ap.parse_args()

    tmp = tempfile.mkdtemp()
    hapi.db_begin(tmp)
    out = ["# mcfost -pressure_broadening: line-shape parameters from HITRAN (T_ref = 296 K), retrieved %s" % date.today().isoformat(),
           "# with the HITRAN API (tools/hitran_pressure_broadening.py in the mcfost repository).",
           "# Please cite the HITRAN edition (HITRAN2024: Gordon et al. 2026, JQSRT 353, 109807) and the original",
           "# sources of the broadening parameters (hitran.org/citepolicy).",
           "# freq [GHz]   gamma_H2 [cm-1/atm]  n_H2   gamma_He [cm-1/atm]  n_He   ! species, v', v'', branch J''"]
    n_tot = 0
    for M, I, label in SPECIES:
        name = "%s_%d_%d" % (label, M, I)
        try:
            hapi.fetch(name, M, I, args.numin, args.numax,
                       Parameters=["nu", "gamma_H2", "n_H2", "gamma_He", "n_He"])
        except Exception as e:
            print("skipping %s: %s" % (label, e))
            continue
        n = 0
        with open(os.path.join(tmp, name + ".data")) as f:
            for line in f:
                nu = float(line[3:15])
                extra = line.rstrip("\n").split(",")[-4:]
                try:
                    gH2, nH2, gHe, nHe = (float(x) for x in extra)
                except ValueError:
                    continue  # no H2/He broadening for this line
                vup, vlow = line[67:82].strip(), line[82:97].strip()
                quanta = line[112:127].strip()
                out.append("%16.7f %10.5f %7.3f %10.5f %7.3f   ! %s v=%s-%s %s" %
                           (nu * CM1_TO_GHZ, gH2, nH2, gHe, nHe, label, vup, vlow, quanta))
                n += 1
        print("%s: %d lines" % (label, n))
        n_tot += n
    with open(args.output, "w") as f:
        f.write("\n".join(out) + "\n")
    print("%d lines written to %s" % (n_tot, args.output))

if __name__ == "__main__":
    main()
