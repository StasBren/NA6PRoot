# Cluster threshold scan (percent of the anode charge) and Prototype 3 cluster simulation, 29 Dec 2026

Design cell, frozen central33 K2A, 2100 V, 200 ns, 35,147 native LUT2 crossings, threshold on Q_strip / Q_anode of the same crossing.

| threshold % | strips in the main cluster | plane charge kept % | U and V found % |
|---:|---:|---:|---:|
| 1 | 4.58 | 88.5 | 100 |
| 2 | 3.20 | 75.4 | 100 |
| 3 | 2.24 | 59.9 | 99.9 |
| 4 | 1.35 | 39.8 | 96.4 |
| 4.5 | 1.05 | 32.2 | 44.6 |

977 Garfield++ muons agree (4.57, 3.17, 2.24 strips at 1, 2, 3 %). 20 % uniform redistribution or 35 deg avalanches change the size by about 0.01 strips at most.
Scripts: `strip_export.cc`, `clusters.py` (shared by simulation and data, `python3 clusters.py` runs the self-test), `scan_sim.py`, `fig_scan.py`.

`prototype3/`: beam-test chamber with the real pad pattern (1.2 x 2 mm pads, two interleaved families, 2.4 mm pitch of one coordinate, tan alpha 0.6; Table 1 of the memo lists 1.2 mm and 0.3),
Heed + microscopic drift + analytic strip response + VMM3a 200 ns + channel thresholds + dead channels + overlapping particles. The comparison with Run 96 (measured values, tables, figure) is kept out of git and was handed over separately.
