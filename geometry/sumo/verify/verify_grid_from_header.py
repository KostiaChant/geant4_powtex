"""Replicate the C++ SumoVoxelGrid::Center world position (phi=0 forward) in python,
reading corners from the GENERATED header include/endcap/SumoEnvelopeData.hh, and compare
to the authoritative POWTEXsumo.xml voxel centers. Exercises the R_mod frame round-trip."""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reconstruct_from_xlsx as rx  # noqa: E402
from read_headers import read_envelope  # noqa: E402

# (8,3) per type in VIL..HAR order, and the anode-plane count (= 2*cassettes).
CORNERS, NPLANES = read_envelope()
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

# trilinear() and frame() re-derive SumoVoxelGrid's recipe on purpose -- they are the thing
# under test, so sharing one copy with the sibling audits would make them agree by
# construction. Only the header parsing is shared (read_headers.py).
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
    c8, n_planes = CORNERS[t - 1], NPLANES[t - 1]
    R, origin = frame(c8)
    xml = rx.read_xml_centers(t)          # [s,a,e,x,y,z]
    res = []
    for s, a, e, x, y, zc in xml:
        s, a, e = int(s), int(a), int(e)
        k, side = e // 2, e % 2            # cassette k, plane-local side
        assert 2 * k + side == e
        center_local = R.T @ (trilinear(c8, (s+0.5)/NSTR, (a+0.5)/NWIR, (e+0.5)/n_planes) - origin)
        world = R @ center_local + origin  # phi=0 forward (Rsec = I)
        xml_world = R_SUMOROT @ np.array([x, y, zc])
        res.append(np.linalg.norm(world - xml_world))
    res = np.array(res)
    allmax = max(allmax, res.max())
    print(f"SUMO{t:<2} {len(res):>6} {res.mean():>9.4f} {res.max():>9.4f}")
print(f"\noverall max residual = {allmax:.4f} mm")
print("All five types should be ~0.01 mm (XML storage rounding). SUMO4 used to sit at")
print("~0.46 mm, when the envelope was read from the Sumo{t} sheets' hand-typed Eckpunkte")
print("table; extract_envelope.py now sources the Main sheet's live formulas, which carry")
print("neither that offset nor SUMO5's VIR/VAL swap.")
