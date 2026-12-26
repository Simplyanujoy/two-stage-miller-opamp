# Design and Simulation of a Two-Stage Miller-Compensated CMOS Op-Amp

## 1. Objective and assumptions
Design for VDD = 1.8 V, CL = 2 pF, with gain ≥ 60 dB, GBW ≈ 10 MHz, PM ≥ 60°, slew rate ≥ 10 V/µs, power ≤ 300 µW.
Models are generic 180 nm-style Level-1 (Vt = ±0.45 V, µnCox = 300 µA/V², µpCox = 60 µA/V², λ = 0.1 V⁻¹). They are not a foundry PDK.

## 2. Topology
NMOS differential pair (M1 inverting, M2 non-inverting), PMOS mirror load (M3, M4), tail source M5, PMOS common-source second stage (M6) with NMOS current load (M7), bias diode M8, and Rz in series with Cc.

## 3. Design procedure
1. Cc > 0.22·CL = 0.44 pF. Chosen: 1 pF.
2. Tail current ≥ SR·Cc = 10 µA. Chosen: 12 µA.
3. gm1 = 2π·GBW·Cc = 62.8 µS, so (W/L)1,2 = gm1²/(2·kn·ID) = 1.1.
4. (W/L)3,4 = 5 (overdrive about 0.2 V); (W/L)5 = (W/L)8 = 4.
5. gm6 ≥ 10·gm1. Chosen about 700 µS, so (W/L)6 = 58. M6 has the same Vsg as M4, which limits systematic offset.
6. (W/L)7 = (W/L)5 · I6/I5 = 23.2.
7. Rz = 1/gm6 ≈ 1.43 kΩ moves the right-half-plane zero to very high frequency.

L = 0.5 µm for all devices.

| Device | M1, M2 | M3, M4 | M5, M8 | M6 | M7 |
|---|---|---|---|---|---|
| W (µm) | 0.55 | 2.5 | 2 | 29 | 11.6 |

## 4. Results
From the included Python nodal solver (src/opamp.py).

| Parameter | Target | Result |
|---|---|---|
| DC gain | ≥ 60 dB | 70.5 dB |
| Unity-gain frequency | ≈ 10 MHz | 9.72 MHz |
| Phase margin | ≥ 60° | 79.1° |
| Slew rate (+ / −) | ≥ 10 V/µs | 11.6 / 11.1 V/µs |
| CMRR (10 Hz) | – | 76.8 dB |
| PSRR+ (10 Hz) | – | 76.1 dB |
| Power | ≤ 300 µW | 172 µW |
| Unity-gain tracking range (±10 mV) | – | 0.44–1.64 V |

All transistors are in saturation at the operating point. The tracking range is wider at the low end than the all-saturation input range (about 0.77 V minimum), because M5 can enter triode while feedback still holds the output.

![Bode](images/bode.png)
![Step](images/step.png)
![Range](images/icmr.png)

## 5. Parameter sweeps
| Sweep | UGF (MHz) | PM (°) |
|---|---|---|
| Cc = 0.5 / 1 / 2 pF | 18.31 / 9.72 / 4.95 | 68.3 / 79.1 / 84.7 |
| CL = 1 / 2 / 5 pF | 9.85 / 9.72 / 9.09 | 84.0 / 79.1 / 66.8 |
| Rz ≈ 0 / 1.43 / 4.3 kΩ | 9.74 / 9.72 / 9.90 | 74.1 / 79.1 / 88.8 |

A larger Cc trades bandwidth for phase margin, and a heavier load lowers the second pole.

## 6. Limitations
No body effect, junction capacitances, velocity saturation or noise analysis. Process corners and temperature are simplified shifts in mobility and Vt with an ideal reference current; mismatch covers only the input pair and mirror. These results are listed in the README and come from the Python solver only. Expect different numbers with a real PDK.
