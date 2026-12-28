# Can the two cathodes carry opposite signals? (28 Dec 2026)
Input: `single_ion_plane_response.csv` (separate diagnostic, 3+3 mm design cell, 2100 V; plane totals, ion + electron). Every R and C of the filter is an ASSUMPTION.
Run: `python3 circuit_demo.py single_ion_plane_response.csv`. Sign: physical charge on the metal.

| finding | status |
|---|---|
| anode held at fixed voltage: both planes same sign, other/ion side = 0.77 at 200 ns; anode carries the opposite charge | model result |
| anode floating, no bypass, plane totals: exactly opposite (-9.4 / +9.4 fA at 200 ns) | model result |
| opposite signs disappear once bypass capacitance at the wire > 0.15 x detector capacitance, or R x C below about 1 us | model result |
| the floating correction is spread along the whole wire; a cluster covering 1.5 % of it keeps ratio 0.77 | model result (assumes uniform wire potential, ns propagation) |
| detector capacitance 8.4 pF/m per wire: about 56 pF for 10 wires x 0.67 m | thin-wire formula; group size assumed |
| Prototype 3 is read out on one side; both coordinates are on the same cathode | A. Milov memo, 30 Aug 2026, Table 1 and sec. 2.4 |
| hit format stores an unsigned ADC peak, no waveform, no polarity | vmm-sdat `Hit` structure |
| filter schematic, R, C, node of the bypass capacitor, wire groups | UNKNOWN |

Consequence: the beam-test files cannot test this question. A two-sided chamber (Prototype 1) with signed waveforms can.
Run 92 itself was not available for this note; the format was checked on Run 96 from the same chamber and day.
