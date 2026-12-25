# Two-Stage Miller-Compensated CMOS Op-Amp

Design and simulation of a 1.8 V op-amp with nulling-resistor compensation, including a small Python circuit simulator (DC, AC, transient) built on Level-1 MOSFET equations, and matching ngspice netlists.

## Key results (nominal, 2 pF load)
| DC gain | UGF | Phase margin | Slew rate | CMRR | PSRR+ | Power |
|---|---|---|---|---|---|---|
| 70.5 dB | 9.72 MHz | 79.1° | 11.6 / 11.1 V/µs | 76.8 dB | 76.1 dB | 172 µW |

![Bode plot](docs/images/bode.png)

## Robustness
| Condition | Gain (dB) | UGF (MHz) | PM (°) |
|---|---|---|---|
| 5 process corners | 69.2 to 71.6 | 8.89 to 10.51 | 77.1 to 80.8 |
| −40 to 125 °C | 66.7 to 73.8 | 7.85 to 11.78 | 78.3 to 80.0 |
| VDD ±10 % | 70.2 to 70.8 | 9.64 to 9.81 | 79.1 |

**Known weakness:** 100-run Monte Carlo (AVT = 4 mV·µm, input pair and mirror) gives an input offset sigma of about 11.4 mV, because the devices are small. Larger device area would reduce it, at the cost of added capacitance.

## Run
```bash
pip install -r requirements.txt
python src/opamp.py      # nominal analysis and plots
python src/analysis.py   # corners, temperature, supply, mismatch
pytest -q                # spec checks
cd spice && ngspice ac.cir
```

## Layout
`src/` simulator and analyses · `spice/` netlists · `tests/` spec checks · `docs/design.md` hand calculations and sizing · `results/` outputs

## Limitations
Generic models, not a foundry PDK. No body effect, junction capacitance, velocity saturation or noise analysis. Corners and temperature are simplified shifts in mobility and Vt, with an ideal reference current. Reported numbers come from the Python solver.

## ngspice verification (nominal)
| Parameter | ngspice | Python solver |
|---|---|---|
| DC gain | 70.47 dB | 70.5 dB |
| Unity-gain frequency | 9.73 MHz | 9.72 MHz |
| Phase margin | 79.1° | 79.1° |
| Slew rate (+ / −) | 11.1 / 10.7 V/µs | 11.6 / 11.1 V/µs |

The ngspice slew rate is measured from 20 % to 80 % of the step; the Python value is the peak slope. Corner, temperature, supply and mismatch results are from the Python solver only.
