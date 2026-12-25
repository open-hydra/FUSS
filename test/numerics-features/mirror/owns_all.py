#!/usr/bin/env python3
"""owns_all.py <run.log> <ranks>: every rank owns a block, by either of two proofs from rank 0's report (the partition
line of Mod_MPI and the ghost schedule of Mod_GhostExchange).
(a) the balance, ideal / largest load: a rank without a block leaves every cell on ranks-1 ranks and caps it at
(ranks-1)/ranks of ideal, so a printed balance above that by more than its rounding (0.05) proves that no rank idles; it
cannot tell very unequal blocks (on 2 ranks, blocks a > b both owned print 50 (1 + b/a) %).
(b) the ghost schedule: rank 0 sends to, or receives from, a rank only across a connection between a block it owns and
a block that rank owns; ranks-1 partner ranks prove that rank 0 and every other rank own a block, whatever the blocks'
sizes (the decks' blocks are connected).
Exit 1 with "a rank may own no block" when neither proves it. Used by run_mirror.sh and run_reversed.sh."""
import re, sys
log, np = sys.argv[1], int(sys.argv[2])
text = open(log, errors="replace").read()
m = re.findall(r"FUSS MPI partition: (\d+) blocks over (\d+) ranks, balance\s*([0-9.]+)% of ideal", text)
if len(m) != 1:
    sys.exit("%s: %d partition reports, one expected" % (log, len(m)))
nb, nr, bal = int(m[0][0]), int(m[0][1]), float(m[0][2])
if nr != np:
    sys.exit("%s: the partition report has %d ranks, %d launched" % (log, nr, np))
g = re.findall(r"Ghost schedule: (\d+) send ranks, (\d+) recv ranks", text)
partners = max(int(g[0][0]), int(g[0][1])) if len(g) == 1 else -1
proofs = []
if bal > 100.0 * (np - 1) / np + 0.05:
    proofs.append("balance %.1f%% > %.2f%%" % (bal, 100.0 * (np - 1) / np + 0.05))
if np > 1 and partners == np - 1:
    proofs.append("rank 0 exchanges with %d ranks" % partners)
if not proofs:
    sys.exit("%s: balance %.1f%% of ideal, %d blocks over %d ranks, rank 0 exchanges with %s ranks: a rank may own no "
             "block" % (log, bal, nb, nr, partners if partners >= 0 else "an unknown number of"))
print("%s: %d blocks over %d ranks: every rank owns a block (%s)" % (log, nb, nr, "; ".join(proofs)))
