"""Robustness study: process corners, temperature, supply and input-pair mismatch."""
import csv, numpy as np, matplotlib.pyplot as plt
import opamp as o

KP0, VT0, VDD0 = dict(o.KP), dict(o.VT), o.VDD
# first letter = NMOS, second = PMOS: (mobility factor, threshold shift)
SPEED = {'t':(1.0,0.0), 'f':(1.15,-0.05), 's':(0.85,0.05)}

def set_conditions(corner='tt', temp=27, vdd=1.8):
    T = temp+273.15
    for dev, c in zip('np', corner):
        k, dv = SPEED[c]
        o.KP[dev] = KP0[dev]*k*(T/300.15)**-1.5
        o.VT[dev] = VT0[dev]+dv-1e-3*(temp-27)
    o.VDD = vdd

def measure(label, **cond):
    set_conditions(**cond)
    *_, gain, ugf, pm = o.metrics(o.BASE)
    set_conditions()
    return dict(case=label, gain_dB=round(float(gain),1), ugf_MHz=round(float(ugf)/1e6,2), pm_deg=round(float(pm),1))

def pvt():
    rows  = [measure(c.upper(), corner=c) for c in ('tt','ff','ss','fs','sf')]
    rows += [measure(f'{t} C', temp=t) for t in (-40,27,125)]
    rows += [measure(f'{v} V', vdd=v) for v in (1.62,1.8,1.98)]
    return rows

def mismatch(n=100, avt=4e-9, seed=1):
    """Monte Carlo input offset; Pelgrom sigma(Vt)=AVT/sqrt(WL), AVT in V*m (4 mV*um)."""
    rng = np.random.default_rng(seed); off=[]
    for _ in range(n):
        dvt = {m: rng.normal(0, avt/np.sqrt(o.WL[m]*o.L*o.L)) for m in ('M1','M2','M3','M4')}
        _, src = o.bias_point(dict(o.BASE, dvt=dvt))
        off.append((src['inp']-src['inn'])*1e3)
    return np.array(off)

if __name__ == '__main__':
    rows = pvt()
    with open('results/pvt.csv','w',newline='') as f:
        w=csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
    for r in rows: print(r)
    off = mismatch()
    print(f'offset: mean {off.mean():.2f} mV, sigma {off.std():.2f} mV')
    plt.hist(off, 20); o.save('offset','Input offset (mV)','Count')
