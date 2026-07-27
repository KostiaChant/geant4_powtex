"""Replicate the C++ SumoVoxelGrid::Center world position (phi=0 forward) in python,
reading corners from the GENERATED header include/endcap/SumoEnvelopeData.hh, and compare
to the authoritative POWTEXsumo.xml voxel centers. Exercises the R_mod frame round-trip."""
import re, sys
from pathlib import Path
import numpy as np

ROOT = Path("/mnt/ssd/kostiantyn/PowTex/geant4_powtex")
sys.path.insert(0, str(ROOT / "geometry/sumo/verify"))
import reconstruct_from_xlsx as rx

HDR = (ROOT / "include/endcap/SumoEnvelopeData.hh").read_text()

def parse_corners():
    blocks = re.findall(r"//\s*SUMO(\d)\n(.*?)\n\s*\},", HDR, re.S)
    mods = {}
    for t, blk in blocks:
        rows = re.findall(r"\{\s*([-\d.]+),\s*([-\d.]+),\s*([-\d.]+)\}", blk)
        mods[int(t)] = np.array([[float(a) for a in r] for r in rows])  # (8,3), order VIL..HAR
    return mods

CORNERS = parse_corners()
NC = {1: 4, 2: 6, 3: 8, 4: 12, 5: 16}
NSTR, NWIR = 16, 16

# Header corners live in the world beam=z frame (post R_SUMOROT); read_xml_centers returns
# the raw CDT beam=x <location>. Bring the XML centres into the world frame to compare.
def _Rx(d): c,s=np.cos(np.radians(d)),np.sin(np.radians(d)); return np.array([[1,0,0],[0,c,-s],[0,s,c]])
def _Ry(d): c,s=np.cos(np.radians(d)),np.sin(np.radians(d)); return np.array([[c,0,s],[0,1,0],[-s,0,c]])
R_SUMOROT = _Ry(90) @ _Rx(-90)

def corner(c8, i, j, k):  # index = i*4 + j*2 + k
    return c8[i * 4 + j * 2 + k]

def trilinear(c8, u, v, w):
    out = np.zeros(3)
    for i in (0, 1):
        wu = u if i else 1 - u
        for j in (0, 1):
            wv = v if j else 1 - v
            for k in (0, 1):
                ww = w if k else 1 - w
                out += wu * wv * ww * corner(c8, i, j, k)
    return out

def frame(c8):
    V = c8[[0,1,2,3]].mean(0); H = c8[[4,5,6,7]].mean(0)
    I = c8[[0,1,4,5]].mean(0); A = c8[[2,3,6,7]].mean(0)
    origin = c8.mean(0)
    z = np.cross(c8[1]-c8[0], c8[2]-c8[0]); z /= np.linalg.norm(z)
    if z @ (H - V) < 0: z = -z
    wdir = A - I
    y = wdir - (wdir @ z) * z; y /= np.linalg.norm(y)
    x = np.cross(y, z); x /= np.linalg.norm(x)
    R = np.column_stack([x, y, z])   # local->world (columns = local axes)
    return R, origin

print(f"{'type':>6} {'nvox':>6} {'mean_mm':>9} {'max_mm':>9}   (C++ replicated centre vs XML)")
allmax = 0.
for t in range(1, 6):
    c8 = CORNERS[t]
    R, origin = frame(c8)
    xml = rx.read_xml_centers(t)          # [s,a,e,x,y,z]
    res = []
    for s, a, e, x, y, zc in xml:
        s, a, e = int(s), int(a), int(e)
        k, side = e // 2, e % 2            # cassette k, plane-local side
        assert 2 * k + side == e
        center_local = R.T @ (trilinear(c8, (s+0.5)/NSTR, (a+0.5)/NWIR, (e+0.5)/NC[t]) - origin)
        world = R @ center_local + origin  # phi=0 forward (Rsec = I)
        xml_world = R_SUMOROT @ np.array([x, y, zc])
        res.append(np.linalg.norm(world - xml_world))
    res = np.array(res)
    allmax = max(allmax, res.max())
    print(f"SUMO{t:<2} {len(res):>6} {res.mean():>9.4f} {res.max():>9.4f}")
print(f"\noverall max residual = {allmax:.4f} mm")
print("SUMO4 carries the known uncorrected ~0.46mm xlsx offset; others should be ~0.01mm.")
