"""Say what happened to a docked interface during a simulation.

Five tables written by the pipeline are read for each run.

  numcont.xvg       the number of atom pairs of the two chains within 0.4 nm
  mindist_AB.xvg    the shortest distance between the two chains, in nm
  defa_on_ptka.xvg  the RMSD of the DefA alpha carbons after fitting the
                    structure on the PtkA alpha carbons, in nm
  ptka_fold.xvg     the RMSD of the PtkA alpha carbons on themselves, in nm
  defa_fold.xvg     the RMSD of the DefA alpha carbons on themselves, in nm

The last two say whether either protein changed shape, as a check that
nothing came apart.

The first window is the first 5 ns and the last window the last 20 ns. A run
is called held when the two chains still touch in the last window, that is
when the shortest distance stays below 0.4 nm, and when DefA has moved less
than 1.0 nm on PtkA. Both numbers are set here and are not measurements.

The gap is also reported as its largest value over every saved frame of the
run, so contact is read from the whole trajectory and not from the last
window alone.

Use: python3 interface_trace.py FOLDER [FOLDER ...]
"""
import os
import sys

FIRST = 5.0
LAST = 20.0
TOUCHING = 0.4
MOVED = 1.0


def read(path):
    times = []
    values = []
    for line in open(path):
        if line.startswith(("#", "@")):
            continue
        parts = line.split()
        if len(parts) >= 2:
            times.append(float(parts[0]))
            values.append(float(parts[1]))
    return times, values


def window(times, values, start, end):
    chosen = []
    for i in range(len(times)):
        if start <= times[i] <= end:
            chosen.append(values[i])
    if not chosen:
        return 0.0
    return sum(chosen) / len(chosen)


print("%-16s %6s %9s %9s %7s %7s %8s %7s %7s  %s" % (
    "run", "ns", "contacts", "contacts", "gap nm", "gap nm", "moved nm",
    "PtkA nm", "DefA nm", "outcome"))
print("%-16s %6s %9s %9s %7s %7s %8s %7s %7s" % (
    "", "", "first", "last", "last", "max", "last", "fold", "fold"))

for folder in sys.argv[1:]:
    times, contacts = read(folder + "/numcont.xvg")
    gap_times, gaps = read(folder + "/mindist_AB.xvg")
    rms_times, moved = read(folder + "/defa_on_ptka.xvg")
    pf_times, ptka_fold = read(folder + "/ptka_fold.xvg")
    df_times, defa_fold = read(folder + "/defa_fold.xvg")

    end = times[-1]
    first = window(times, contacts, 0.0, FIRST)
    last = window(times, contacts, end - LAST, end)
    gap = window(gap_times, gaps, end - LAST, end)
    gap_max = max(gaps)
    drift = window(rms_times, moved, end - LAST, end)
    ptka_shape = window(pf_times, ptka_fold, end - LAST, end)
    defa_shape = window(df_times, defa_fold, end - LAST, end)

    if gap_max > TOUCHING:
        outcome = "the chains part"
    elif drift > MOVED:
        outcome = "DefA moves across PtkA"
    else:
        outcome = "held"

    print("%-16s %6.1f %9.0f %9.0f %7.2f %7.2f %8.2f %7.2f %7.2f  %s" % (
        os.path.basename(folder), end, first, last, gap, gap_max, drift,
        ptka_shape, defa_shape, outcome))
