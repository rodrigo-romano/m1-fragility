"""Ground-motion record properties for the slides and the record table.

Usage (records folder of the mounted S3 bucket, ~/mnt/records):
    cd ~/mnt/records && python3 -I /path/to/record_props.py OLE_short_2019_* SLE_short_2019_* \
        > disp_fragility/data/record_props_t04d_z60_2019cs.csv

Reads <record>/manifest.json and <record>/base_acc.f64 (float64, 3 x N, x/y/z
in m/s^2, as stored by the bucket). Prints CSV: duration, peak acceleration
per component (g), time of the peak horizontal resultant, RotD50
Sa(0.1 s, 5%) (g, the AECOM scaling measure) and Sa(0.1 s) of the vertical.
The records are decimated back to their 1 kHz source rate before the
oscillator response. Requires numpy and scipy.
"""
import json, sys, numpy as np
from scipy.signal import cont2discrete, ss2tf, lfilter
T, z = 0.1, 0.05; w = 2*np.pi/T
A = np.array([[0,1],[-w*w,-2*z*w]]); B = np.array([[0],[-1]]); C = np.array([[1,0]]); D = np.array([[0]])
th = np.radians(np.arange(0,180,1))
print("record,dur_s,pga_x_g,pga_y_g,pga_z_g,t_pga_s,sa_rotd50_g,sa_z_g")
for r in sys.argv[1:]:
    m = json.load(open(f"{r}/manifest.json")); dt = m["dt"]; g = m["g"]
    a = np.fromfile(f"{r}/base_acc.f64","<f8").reshape(3,-1).T
    k = max(1,int(round(1e-3/dt))); a = a[::k]; h = dt*k
    Ad,Bd,Cd,Dd,_ = cont2discrete((A,B,C,D), h, method="foh"); b, aa = ss2tf(Ad,Bd,Cd,Dd)
    u = [lfilter(b[0], aa, a[:,i]) for i in range(3)]
    pk = np.array([np.abs(u[0]*np.cos(t) + u[1]*np.sin(t)).max() for t in th])
    ah = np.hypot(a[:,0],a[:,1]); i = ah.argmax()
    name = r.rstrip("/").split("/")[-1]
    print(f"{name},{len(a)*h:.1f},{np.abs(a[:,0]).max()/g:.3f},{np.abs(a[:,1]).max()/g:.3f},{np.abs(a[:,2]).max()/g:.3f},{i*h:.2f},{w*w*np.median(pk)/g:.3f},{w*w*np.abs(u[2]).max()/g:.3f}")
