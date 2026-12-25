* Two-stage Miller op-amp (generic 180 nm-style Level-1 models)
.model nm nmos (level=1 vto=0.45 kp=300u lambda=0.1 tox=4n cgso=0.3n cgdo=0.3n)
.model pm pmos (level=1 vto=-0.45 kp=60u lambda=0.1 tox=4n cgso=0.3n cgdo=0.3n)
.param ccomp=1p rz=1.43k cload=2p
.subckt opamp inp inn out vdd
M1 x    inn  tail 0   nm W=0.55u L=0.5u
M2 o1   inp  tail 0   nm W=0.55u L=0.5u
M3 x    x    vdd  vdd pm W=2.5u  L=0.5u
M4 o1   x    vdd  vdd pm W=2.5u  L=0.5u
M5 tail bias 0    0   nm W=2u    L=0.5u
M6 out  o1   vdd  vdd pm W=29u   L=0.5u
M7 out  bias 0    0   nm W=11.6u L=0.5u
M8 bias bias 0    0   nm W=2u    L=0.5u
Iref vdd bias 12u
Rz o1 z {rz}
Cc z out {ccomp}
.ends
