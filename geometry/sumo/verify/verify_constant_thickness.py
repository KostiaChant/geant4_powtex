"""Independent numerical audit of the constant-thickness endcap construction.

Replicates, in the module-local frame, the per-corner lattice-line offset recipe that
SumoVoxelGrid / EndcapDetectorBuilder use to grow the Al cathode substrate, the B4C
converter coats, and the haube (Al shell + B4C lining) outward from the trilinear gas
envelope (see src/endcap/SumoVoxelGrid.cc WNodeShift / VSideShift, plus the w-parameter
inset that EndcapDetectorBuilder.cc:207-209 builds inline as gap/2 + Althick + wall_seam). For
every one of the 5 SUMO module types and every cassette it samples each structural wall
on a grid, measures its thickness along the face normal, and asserts the deviation from
the nominal Althick / Bthick stays within tolerance -- the empirical cross-check behind
thickness_proof.md Theorem 2 / the §6 numerical table.

The offset core is d(t) = (t / (n̂·D)) · D where D = LocalCorner(u,v,1) - LocalCorner(u,v,0)
is the per-corner lattice line (fan chord) and n̂ is the node-quad normal. |D| cancels, so
each corner lands at exactly normal distance t on a face parallel to the node quad -- the
/cosθ generalisation of the Mantel builder's Althick/cos(θ_x). The old mean-chord
DParam conversion this replaced gave ±40% thickness variation across a module face.

Thicknesses, clearances and the per-type cassette gap are PARSED from DetectorConfig.hh at
run time (read_headers.read_config) rather than mirrored as literals. They used to be
literals, and between commits 1da041c and dd5ce44 this audit went on reporting PASS against
a 0.3 mm cassette gap that the build had cut to 1 um. Prints a per-module worst-deviation
table and exits nonzero if any wall/epsilon/gap breaches tolerance, so it can gate a build.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read_headers import read_config, read_envelope  # noqa: E402

cfg = read_config()
CORNERS, NPLANES = read_envelope()
AL, B = cfg.Althick, cfg.Bthick
EPSI, EPSC = cfg.gas_side_margin_inner, cfg.gas_conv_gap
DU, DV = cfg.gas_strip_margin, cfg.gas_wire_margin
NS = NW = 16                           # n_strips, n_wires


def bilerp(c4, s, t):
    return ((1-s)*(1-t)*c4[0] + s*(1-t)*c4[1] + (1-s)*t*c4[2] + s*t*c4[3])


UNIT = ((0., 1.), (0., 1.))


def pair_gap(face_a, face_b, fpa=UNIT, fpb=UNIT, nsamp=7):
    """Min/max separation of two bilinear faces, along face a's local normal.

    Sampled at matched trilinear (u,v). Pass the faces' (u,v) footprints as fpa/fpb when they
    differ -- a gas voxel face spans one cell while the wall face it looks at spans the whole
    module -- so the two faces are always evaluated at the same physical (u,v).
    """
    (ua, ua1), (va, va1) = fpa
    (ub, ub1), (vb, vb1) = fpb
    vals = []
    for s in np.linspace(0, 1, nsamp):
        for t in np.linspace(0, 1, nsamp):
            sb = (ua + s*(ua1-ua) - ub) / (ub1-ub)
            tb = (va + t*(va1-va) - vb) / (vb1-vb)
            a = bilerp(face_a, s, t)
            b = bilerp(face_b, sb, tb)
            ds = (1-t)*(face_a[1]-face_a[0]) + t*(face_a[3]-face_a[2])
            dt = (1-s)*(face_a[2]-face_a[0]) + s*(face_a[3]-face_a[1])
            n = np.cross(ds, dt)
            n /= np.linalg.norm(n)
            vals.append(abs((b-a) @ n))
    return min(vals), max(vals)


results, theo = {}, {}
for idx in range(5):
    m = idx + 1
    Nc = NPLANES[idx]
    GAP = cfg.cassette_gap[idx]
    c8 = CORNERS[idx]

    # tri() and the local frame below re-derive SumoVoxelGrid's recipe on purpose -- they
    # are what is under test, so importing a shared copy would make this script and its
    # siblings agree by construction. Only the header parsing is shared (read_headers.py).
    def tri(u, v, w):
        out = np.zeros(3)
        for i in (0, 1):
            wu = u if i else 1-u
            for j in (0, 1):
                wv = v if j else 1-v
                for k in (0, 1):
                    ww = w if k else 1-w
                    out += wu*wv*ww*c8[i*4+j*2+k]
        return out

    V, H = c8[:4].mean(0), c8[4:].mean(0)
    I, A = c8[[0, 1, 4, 5]].mean(0), c8[[2, 3, 6, 7]].mean(0)
    origin = c8.mean(0)
    z = np.cross(c8[1]-c8[0], c8[2]-c8[0]); z /= np.linalg.norm(z)
    if z @ (H-V) < 0: z = -z
    wd = A-I; y = wd-(wd@z)*z; y /= np.linalg.norm(y)
    x = np.cross(y, z)
    R = np.column_stack([x, y, z])
    local = lambda u, v, w: R.T @ (tri(u, v, w) - origin)
    d_strip = (H-V) @ z
    d_wire = np.linalg.norm(local(.5, 1, .5) - local(.5, 0, .5))
    tw = local(.5, .5, 1) - local(.5, .5, 0)
    a_dir = local(.5, 1., .5) - local(.5, 0., .5)

    def node_n(e):
        w = e/Nc
        q = [local(0, 0, w), local(1, 0, w), local(1, 1, w), local(0, 1, w)]
        n = np.cross(q[2]-q[0], q[3]-q[1]); n /= np.linalg.norm(n)
        return n if n@tw > 0 else -n

    def wshift(e, t, u, v):
        D = local(u, v, 1.) - local(u, v, 0.)
        return (t / (node_n(e) @ D)) * D

    def vside_n(side, w0, w1):
        q = [local(0, side, w0), local(1, side, w0), local(1, side, w1), local(0, side, w1)]
        n = np.cross(q[2]-q[0], q[3]-q[1]); n /= np.linalg.norm(n)
        hint = -a_dir if side == 0 else a_dir
        return n if n@hint > 0 else -n

    def vshift(side, w0, w1, t, u, w):
        n = vside_n(side, w0, w1)
        D = local(u, 1., w) - local(u, 0., w)
        if side == 0: D = -D
        return (t / (n @ D)) * D

    def wparam_inset(e, t):
        # t is the wall/coat target (gap/2 + Althick[+ Bthick]); the seam is what keeps the
        # butt joint off the cap's inner face -- EndcapDetectorBuilder.cc:208-209 adds
        # config_.wall_seam to exactly these two targets.
        n = node_n(e)
        g = min(n @ (local(i, j, 1) - local(i, j, 0)) for i in (0, 1) for j in (0, 1))
        return (t + cfg.wall_seam) / g

    pu_conv, pu_wall = B/d_strip, (B+AL)/d_strip
    pv_conv, pv_wall = B/d_wire, (B+AL)/d_wire
    t_gc, t_gb = AL/2 + B + EPSI, GAP/2 + AL + B + EPSC
    worst = {}
    # Fact A residual: CellAbout takes halfz from corner 0 alone and drops the other three
    # corners' local z, so a slab quad that is not exactly horizontal is silently projected.
    # This is the one measured assumption the whole proof rests on -- track what it absorbs.
    flat = 0.

    def znonflat(e, wn, u, vts):
        zs = [(local(u, v, wn) + wshift(e, t, u, v))[2] for v, t in vts]
        return max(zs) - min(zs)

    def rec(label, lohi, nominal):
        lo, hi = lohi
        err = max(abs(lo-nominal), abs(hi-nominal)) / nominal
        if label not in worst or err > worst[label][0]:
            worst[label] = (err, nominal)

    def wface(e, wn, t, uc, vc):
        """node-plane face: 4 corners (bilerp order) at footprint (uc0,uc1)x(vc0,vc1)."""
        return [local(u, v, wn) + wshift(e, t, u, v)
                for v in vc for u in uc]

    def vface(side, w0, w1, t, uc, wc):
        return [local(u, side, w) + vshift(side, w0, w1, t, u, w)
                for w in wc for u in uc]

    for k in range(Nc//2):
        wc_, wl, wh = (2*k+1)/Nc, 2*k/Nc, (2*k+2)/Nc
        ec, e_lo, e_hi = 2*k+1, 2*k, 2*k+2
        # cathode stack
        uc, vc = (0., 1.), (0., 1.)
        rec("cathode Al", pair_gap(wface(ec, wc_, -AL/2, uc, vc),
                                   wface(ec, wc_, AL/2, uc, vc)), AL)
        rec("cathode B4C", pair_gap(wface(ec, wc_, AL/2, uc, vc),
                                    wface(ec, wc_, AL/2+B, uc, vc)), B)
        for u in uc:  # substrate z-polygons: (v, t) of the four lateral corners
            flat = max(flat, znonflat(ec, wc_, u,
                                      ((0, -AL/2), (1, -AL/2), (1, AL/2), (0, AL/2))))
        # caps at both boundary nodes
        for e, wn, sg in ((e_lo, wl, +1), (e_hi, wh, -1)):
            ucW, vcW = (-pu_wall, 1+pu_wall), (-pv_wall, 1+pv_wall)
            ucB, vcB = (-pu_conv, 1+pu_conv), (-pv_conv, 1+pv_conv)
            for u in ucW:
                flat = max(flat, znonflat(e, wn, u,
                                          ((-pv_wall, sg*GAP/2), (1+pv_wall, sg*GAP/2),
                                           (1+pv_wall, sg*(GAP/2+AL)), (-pv_wall, sg*(GAP/2+AL)))))
            rec("haube Al cap", pair_gap(wface(e, wn, sg*GAP/2, ucW, vcW),
                                         wface(e, wn, sg*(GAP/2+AL), ucW, vcW)), AL)
            rec("lining B4C cap", pair_gap(wface(e, wn, sg*(GAP/2+AL), ucB, vcB),
                                           wface(e, wn, sg*(GAP/2+AL+B), ucB, vcB)), B)
        # side walls, Al and B4C lining (w-trimmed footprints)
        wbl, wbh = wl + wparam_inset(e_lo, GAP/2+AL), wh - wparam_inset(e_hi, GAP/2+AL)
        wcl, wch = wl + wparam_inset(e_lo, GAP/2+AL+B), wh - wparam_inset(e_hi, GAP/2+AL+B)
        for side in (0, 1):
            rec("haube Al v-wall",
                pair_gap(vface(side, wl, wh, B, (-pu_conv, 1+pu_conv), (wbl, wbh)),
                         vface(side, wl, wh, B+AL, (-pu_conv, 1+pu_conv), (wbl, wbh))), AL)
            rec("lining B4C v-wall",
                pair_gap(vface(side, wl, wh, 0., (0., 1.), (wcl, wch)),
                         vface(side, wl, wh, B, (0., 1.), (wcl, wch))), B)
        # front/back walls: thickness is the z-extent CellAbout derives from the corners, so
        # measure it off local() rather than re-evaluating (pu_wall-pu_conv)*d_strip, which
        # is AL by construction and would test nothing. The spread over the four corners is
        # the Fact A residual (d_strip uses the quad centroids, a corner sits marginally off
        # them).
        def zext(uA, uB, pv, wA, wB):
            zs = [local(uB, v, w)[2] - local(uA, v, w)[2]
                  for v, w in ((-pv, wA), (1+pv, wA), (1+pv, wB), (-pv, wB))]
            return min(zs), max(zs)
        rec("haube Al front/back", zext(-pu_wall, -pu_conv, pv_wall, wbl, wbh), AL)
        rec("lining B4C front/back", zext(-pu_conv, 0., pv_conv, wcl, wch), B)
        # gas clearances for corner + central voxels, both sides
        du, dv = DU/d_strip, DV/d_wire
        for (S, a) in ((0, 0), (7, 7), (15, 15), (0, 15), (15, 0)):
            ug = (S/NS+du, (S+1)/NS-du)
            vg = (a/NW+dv, (a+1)/NW-dv)
            for sd in (0, 1):
                e = 2*k+sd
                t_lo = t_gb if sd == 0 else t_gc
                t_hi = t_gc if sd == 0 else t_gb
                glo = wface(e, e/Nc, t_lo, ug, vg)
                ghi = wface(e+1, (e+1)/Nc, -t_hi, ug, vg)
                # The facing wall surfaces are AS BUILT, on their own footprints: the cathode
                # coat spans the full (0,1)^2, the haube lining the extrapolated cap footprint.
                # Both differ from the gas cell's, so pair_gap maps through (u,v).
                fg = (ug, vg)
                ff = ((0., 1.), (0., 1.))
                fv = ((-pu_conv, 1+pu_conv), (-pv_conv, 1+pv_conv))
                if sd == 0:
                    rec("gas-cavity eps",
                        pair_gap(glo, wface(e, e/Nc, GAP/2+AL+B, *fv), fg, fv), EPSC)
                    rec("gas-coat eps",
                        pair_gap(ghi, wface(e+1, (e+1)/Nc, -(AL/2+B), *ff), fg, ff), EPSI)
                else:
                    rec("gas-coat eps",
                        pair_gap(glo, wface(e, e/Nc, AL/2+B, *ff), fg, ff), EPSI)
                    rec("gas-cavity eps",
                        pair_gap(ghi, wface(e+1, (e+1)/Nc, -(GAP/2+AL+B), *fv), fg, fv), EPSC)
        # inter-cassette air gap
        if k+1 < Nc//2:
            e = 2*k+2
            uc4, vc4 = (0., 1.), (0., 1.)
            rec("inter-cassette gap",
                pair_gap(wface(e, e/Nc, -GAP/2, uc4, vc4),
                         wface(e, e/Nc, GAP/2, uc4, vc4)), GAP)
    # ── Theorem 2 inputs: quad non-planarity delta, normal spread alpha vs the cached face
    # normal, lattice obliquity theta, and the resulting |T-dt|/dt bound. Measured for the
    # w-node quads (cathode + caps) and, separately, the twisted wire-side bands.
    def quad_stats(q, n):
        pl = np.cross(q[1]-q[0], q[3]-q[0]); pl /= np.linalg.norm(pl)
        a = 0.
        for s in np.linspace(0, 1, 5):
            for t in np.linspace(0, 1, 5):
                ds = (1-t)*(q[1]-q[0]) + t*(q[2]-q[3])
                dt = (1-s)*(q[3]-q[0]) + s*(q[2]-q[1])
                nn = np.cross(ds, dt); nn /= np.linalg.norm(nn)
                a = max(a, np.degrees(np.arccos(min(1., abs(nn @ n)))))
        return abs(pl @ (q[2]-q[0])), a

    def obliq(n, D):
        return np.degrees(np.arccos(abs(n @ D) / np.linalg.norm(D)))

    def bound(th, al):
        r = np.radians(al)
        return (np.tan(np.radians(th))*np.tan(r) + .5*r*r) * 100

    nd = na = 0.; nth = []
    for e in range(Nc+1):
        w = e/Nc
        n = node_n(e)
        d, a = quad_stats([local(0, 0, w), local(1, 0, w), local(1, 1, w), local(0, 1, w)], n)
        nd, na = max(nd, d), max(na, a)
        nth += [obliq(n, local(i, j, 1.)-local(i, j, 0.)) for i in (0, 1) for j in (0, 1)]
    bd = ba = 0.; bth = []
    for k in range(Nc//2):
        w0, w1 = 2*k/Nc, (2*k+2)/Nc
        for side in (0, 1):
            n = vside_n(side, w0, w1)
            d, a = quad_stats([local(0, side, w0), local(1, side, w0),
                               local(1, side, w1), local(0, side, w1)], n)
            bd, ba = max(bd, d), max(ba, a)
            bth += [obliq(n, local(u, 1., w)-local(u, 0., w))
                    for u in (0, 1) for w in (w0, w1)]
    theo[m] = (nd, na, min(nth), max(nth), bound(max(nth), na),
               bd, ba, max(bth), bound(max(bth), ba), flat)
    results[m] = worst

def row_tolerance(lab: str, nom: float) -> float:
    """Relative deviation this row may show, as a fraction of its nominal thickness.

    Wall and gap rows are Theorem-2 territory: the deviation is bounded by
    dt * (tan(theta)*tan(alpha) + alpha^2/2), i.e. it scales WITH the offset distance, so
    one relative gate holds at any clearance. Cutting cassette_gap from 0.3 mm to 1 um left
    the inter-cassette row at 0.0019% unchanged, which is exactly this. Worst measured is
    0.3988% on SUMO1's twisted v-wall, against its own 0.4586% band bound.

    The "eps" rows (gas <-> cathode coat, gas <-> haube lining) do NOT behave that way. Those
    two faces sit on different footprints -- one voxel cell against the whole module -- so
    what is measured is a chord mismatch that barely moves when the clearance changes. It
    stayed near 0.9 nm while the clearance went 10 um -> 1 um, and the RELATIVE figure
    therefore jumped 7.6x purely because the denominator shrank.

    So the eps rows are gated on a fixed 10 nm ABSOLUTE budget, expressed as a relative
    number for the table. The printed percentage then means the same physical thing at any
    clearance: it is the deviation as a fraction of a gate that does not move. At the
    current 1 um clearances this is 1%; at 10 um it was 0.1%. This is the same budget the
    per-row absolute check below applies, so the table's "!" and that check now agree
    instead of drifting apart.
    """
    if "eps" not in lab:
        return 0.01
    return 10e-6 / nom


labels = sorted({lab for w in results.values() for lab in w})
print(f"{'':22s}" + "".join(f"  SUMO{m}" for m in results))
fail = False
for lab in labels:
    line = f"{lab:22s}"
    for m, w in results.items():
        err, nom = w[lab]
        tol = row_tolerance(lab, nom)
        flag = " " if err <= tol else "!"
        fail |= err > tol
        line += f" {err*100:7.4f}%{flag}"
    print(line)

# Theorem 2 inputs and the analytic bound each measured value must respect.
print(f"\n{'':22s}" + "".join(f"   SUMO{m}" for m in theo))
for i, (lab, fmt) in enumerate([("node delta [mm]", "8.4f"), ("node alpha [deg]", "8.4f"),
                                ("node theta min [deg]", "8.2f"), ("node theta max [deg]", "8.2f"),
                                ("node BOUND [%]", "8.4f"), ("band delta [mm]", "8.4f"),
                                ("band alpha [deg]", "8.4f"), ("band theta max [deg]", "8.2f"),
                                ("band BOUND [%]", "8.4f"), ("Fact A z-slip [mm]", "8.2e")]):
    print(f"{lab:22s}" + "".join(f" {t[i]:{fmt}}" for t in theo.values()))

# Every measured wall deviation must sit under its own module's analytic bound, and the
# Fact A residual (silently absorbed by CellAbout) must stay far below any wall thickness.
for m, w in results.items():
    nb, bb, fl = theo[m][4]/100, theo[m][8]/100, theo[m][9]
    for lab, (err, nom) in w.items():
        if "front/back" in lab:  # a z-extent: governed by Fact A, not by Theorem 2
            continue
        if "eps" in lab:
            # A gas face and the wall face it looks at are different CHORDS of one offset
            # surface (different footprints), so Theorem 2's same-footprint bound does not
            # apply. The clearance is exact along n_e; only its local-normal projection picks
            # up the chord mismatch times alpha. Gate the absolute deviation instead.
            if err*nom > 1e-5:
                print(f"! SUMO{m} {lab}: {err*nom*1e6:.2f} nm deviation exceeds 10 nm")
                fail = True
            continue
        lim = bb if "v-wall" in lab else nb
        if err > lim * 1.05:
            print(f"! SUMO{m} {lab}: {err*100:.4f}% exceeds bound {lim*100:.4f}%")
            fail = True
    if fl > 1e-3:
        print(f"! SUMO{m} Fact A z-slip {fl:.2e} mm exceeds 1e-3 mm")
        fail = True

print("\nAUDIT", "FAILED" if fail else "PASSED",
      "(walls and gap 1% relative, gas clearances 10 nm absolute,",
      "each also under its analytic bound)")
sys.exit(1 if fail else 0)
