"""Independent numerical audit of the constant-thickness endcap construction.

Re-implements, in the SUMO module frame, the per-corner offset recipe that SumoVoxelGrid
(PlaneNodeShift / WireSideShift) and EndcapDetectorBuilder (p inset gap/2 + Althick + wall_seam)
use to grow the Al cathode, the B4C coats and the haube (Al shell + B4C lining) from the
trilinear gas envelope. For every SUMO module type and cassette it samples each wall, measures
its thickness along the face normal and checks the deviation from Althick / Bthick --
the numerical check of thickness_proof.md Theorem 2.

Parameters: s (strip), w (wire), p (plane), each in [0, 1]; r(s, w, p) is the trilinear point.
Offset: d(t) = (t / (n̂·D)) · D, with D = r(s,w,1) - r(s,w,0) the per-corner lattice line
and n̂ the node-quad normal, so each corner lands at normal distance t.

Geometry values are parsed from DetectorConfig.hh (read_headers.read_config). Prints a
per-type worst-deviation table and exits nonzero if any wall, clearance or gap is out
of tolerance.
"""
import sys

import numpy as np

from read_headers import read_config, read_envelope

cfg = read_config()
CORNERS, NPLANES = read_envelope()
AL, B = cfg.Althick, cfg.Bthick
EPSI, EPSC = cfg.gas_side_margin_inner, cfg.gas_conv_gap
STRIP_MARGIN, WIRE_MARGIN = cfg.gas_strip_margin, cfg.gas_wire_margin
NS = NW = 16                           # n_strips, n_wires


def bilerp(c4, a, b):
    return ((1-a)*(1-b)*c4[0] + a*(1-b)*c4[1] + (1-a)*b*c4[2] + a*b*c4[3])


UNIT = ((0., 1.), (0., 1.))


def pair_gap(face_a, face_b, fpa=UNIT, fpb=UNIT, nsamp=7):
    """Min/max separation of two bilinear faces, along face a's local normal.

    Sampled at matched trilinear (s,w). Pass the faces' (s,w) footprints as fpa/fpb when they
    differ -- a gas voxel face spans one cell while the wall face it looks at spans the whole
    SUMO module -- so the two faces are always evaluated at the same physical (s,w).
    """
    (sa, sa1), (wa, wa1) = fpa
    (sb, sb1), (wb, wb1) = fpb
    vals = []
    for a in np.linspace(0, 1, nsamp):
        for b in np.linspace(0, 1, nsamp):
            a_on_b = (sa + a*(sa1-sa) - sb) / (sb1-sb)
            b_on_b = (wa + b*(wa1-wa) - wb) / (wb1-wb)
            pa = bilerp(face_a, a, b)
            pb = bilerp(face_b, a_on_b, b_on_b)
            da = (1-b)*(face_a[1]-face_a[0]) + b*(face_a[3]-face_a[2])
            db = (1-a)*(face_a[2]-face_a[0]) + a*(face_a[3]-face_a[1])
            n = np.cross(da, db)
            n /= np.linalg.norm(n)
            vals.append(abs((pb-pa) @ n))
    return min(vals), max(vals)


results, theo = {}, {}
for idx in range(5):
    m = idx + 1
    n_planes = NPLANES[idx]
    GAP = cfg.cassette_gap[idx]
    c8 = CORNERS[idx]

    # tri() and the local frame re-derive SumoVoxelGrid's recipe on purpose: a check that
    # imports the code it checks proves nothing.
    def tri(s, w, p):
        out = np.zeros(3)
        for i_s in (0, 1):
            f_s = s if i_s else 1-s
            for i_w in (0, 1):
                f_w = w if i_w else 1-w
                for i_p in (0, 1):
                    f_p = p if i_p else 1-p
                    out += f_s*f_w*f_p*c8[i_s*4+i_w*2+i_p]
        return out

    V, H = c8[:4].mean(0), c8[4:].mean(0)
    I, A = c8[[0, 1, 4, 5]].mean(0), c8[[2, 3, 6, 7]].mean(0)
    origin = c8.mean(0)
    z = np.cross(c8[1]-c8[0], c8[2]-c8[0]); z /= np.linalg.norm(z)
    if z @ (H-V) < 0: z = -z
    wire_dir = A-I; y = wire_dir-(wire_dir@z)*z; y /= np.linalg.norm(y)
    x = np.cross(y, z)
    R = np.column_stack([x, y, z])
    local = lambda s, w, p: R.T @ (tri(s, w, p) - origin)
    d_strip = (H-V) @ z
    d_wire = np.linalg.norm(local(.5, 1, .5) - local(.5, 0, .5))
    toward_p = local(.5, .5, 1) - local(.5, .5, 0)
    wire_dir_local = local(.5, 1., .5) - local(.5, 0., .5)

    def node_n(P):
        p = P/n_planes
        q = [local(0, 0, p), local(1, 0, p), local(1, 1, p), local(0, 1, p)]
        n = np.cross(q[2]-q[0], q[3]-q[1]); n /= np.linalg.norm(n)
        return n if n@toward_p > 0 else -n

    def plane_node_shift(P, t, s, w):
        D = local(s, w, 1.) - local(s, w, 0.)
        return (t / (node_n(P) @ D)) * D

    def side_n(side, p0, p1):
        q = [local(0, side, p0), local(1, side, p0), local(1, side, p1), local(0, side, p1)]
        n = np.cross(q[2]-q[0], q[3]-q[1]); n /= np.linalg.norm(n)
        hint = -wire_dir_local if side == 0 else wire_dir_local
        return n if n@hint > 0 else -n

    def wire_side_shift(side, p0, p1, t, s, p):
        n = side_n(side, p0, p1)
        D = local(s, 1., p) - local(s, 0., p)
        if side == 0: D = -D
        return (t / (n @ D)) * D

    def plane_param_inset(P, t):
        # t is the wall/coat target (gap/2 + Althick[+ Bthick]); EndcapDetectorBuilder adds
        # wall_seam to both, which keeps the wall end off the cap's inner face.
        n = node_n(P)
        g = min(n @ (local(i_s, i_w, 1) - local(i_s, i_w, 0)) for i_s in (0, 1) for i_w in (0, 1))
        return (t + cfg.wall_seam) / g

    ds_conv, ds_wall = B/d_strip, (B+AL)/d_strip
    dw_conv, dw_wall = B/d_wire, (B+AL)/d_wire
    t_gc, t_gb = AL/2 + B + EPSI, GAP/2 + AL + B + EPSC
    worst = {}
    # Fact A residual: CellAbout takes halfz from corner 0 alone and drops the other three
    # corners' local z, so a slab quad that is not exactly horizontal is silently projected.
    # This is the one measured assumption the whole proof rests on -- track what it absorbs.
    flat = 0.

    def znonflat(P, p_node, s, wts):
        zs = [(local(s, w, p_node) + plane_node_shift(P, t, s, w))[2] for w, t in wts]
        return max(zs) - min(zs)

    def rec(label, lohi, nominal):
        lo, hi = lohi
        err = max(abs(lo-nominal), abs(hi-nominal)) / nominal
        if label not in worst or err > worst[label][0]:
            worst[label] = (err, nominal)

    def node_face(P, p_node, t, sc, wc):
        """node-plane face: 4 corners (bilerp order) at footprint (sc0,sc1)x(wc0,wc1)."""
        return [local(s, w, p_node) + plane_node_shift(P, t, s, w)
                for w in wc for s in sc]

    def side_face(side, p0, p1, t, sc, pc):
        return [local(s, side, p) + wire_side_shift(side, p0, p1, t, s, p)
                for p in pc for s in sc]

    for K in range(n_planes//2):
        p_cath, p_lo, p_hi = (2*K+1)/n_planes, 2*K/n_planes, (2*K+2)/n_planes
        P_cath, P_lo, P_hi = 2*K+1, 2*K, 2*K+2
        # cathode stack
        sc, wc = (0., 1.), (0., 1.)
        rec("cathode Al", pair_gap(node_face(P_cath, p_cath, -AL/2, sc, wc),
                                   node_face(P_cath, p_cath, AL/2, sc, wc)), AL)
        rec("cathode B4C", pair_gap(node_face(P_cath, p_cath, AL/2, sc, wc),
                                    node_face(P_cath, p_cath, AL/2+B, sc, wc)), B)
        for s in sc:  # substrate z-polygons: (w, t) of the four lateral corners
            flat = max(flat, znonflat(P_cath, p_cath, s,
                                      ((0, -AL/2), (1, -AL/2), (1, AL/2), (0, AL/2))))
        # caps at both boundary nodes
        for P, p_node, sg in ((P_lo, p_lo, +1), (P_hi, p_hi, -1)):
            scW, wcW = (-ds_wall, 1+ds_wall), (-dw_wall, 1+dw_wall)
            scB, wcB = (-ds_conv, 1+ds_conv), (-dw_conv, 1+dw_conv)
            for s in scW:
                flat = max(flat, znonflat(P, p_node, s,
                                          ((-dw_wall, sg*GAP/2), (1+dw_wall, sg*GAP/2),
                                           (1+dw_wall, sg*(GAP/2+AL)), (-dw_wall, sg*(GAP/2+AL)))))
            rec("haube Al cap", pair_gap(node_face(P, p_node, sg*GAP/2, scW, wcW),
                                         node_face(P, p_node, sg*(GAP/2+AL), scW, wcW)), AL)
            rec("lining B4C cap", pair_gap(node_face(P, p_node, sg*(GAP/2+AL), scB, wcB),
                                           node_face(P, p_node, sg*(GAP/2+AL+B), scB, wcB)), B)
        # side walls, Al and B4C lining (p-trimmed footprints)
        pbl = p_lo + plane_param_inset(P_lo, GAP/2+AL)
        pbh = p_hi - plane_param_inset(P_hi, GAP/2+AL)
        pcl = p_lo + plane_param_inset(P_lo, GAP/2+AL+B)
        pch = p_hi - plane_param_inset(P_hi, GAP/2+AL+B)
        for side in (0, 1):
            rec("haube Al side wall",
                pair_gap(side_face(side, p_lo, p_hi, B, (-ds_conv, 1+ds_conv), (pbl, pbh)),
                         side_face(side, p_lo, p_hi, B+AL, (-ds_conv, 1+ds_conv), (pbl, pbh))), AL)
            rec("lining B4C side wall",
                pair_gap(side_face(side, p_lo, p_hi, 0., (0., 1.), (pcl, pch)),
                         side_face(side, p_lo, p_hi, B, (0., 1.), (pcl, pch))), B)
        # front/back walls: thickness is the z-extent CellAbout derives from the corners, so
        # measure it off local() rather than re-evaluating (ds_wall-ds_conv)*d_strip, which
        # is AL by construction and would test nothing. The spread over the four corners is
        # the Fact A residual (d_strip uses the quad centroids, a corner sits marginally off
        # them).
        def zext(sA, sB, dw, pA, pB):
            zs = [local(sB, w, p)[2] - local(sA, w, p)[2]
                  for w, p in ((-dw, pA), (1+dw, pA), (1+dw, pB), (-dw, pB))]
            return min(zs), max(zs)
        rec("haube Al front/back", zext(-ds_wall, -ds_conv, dw_wall, pbl, pbh), AL)
        rec("lining B4C front/back", zext(-ds_conv, 0., dw_conv, pcl, pch), B)
        # gas clearances for corner + central voxels, both sides
        ds, dw = STRIP_MARGIN/d_strip, WIRE_MARGIN/d_wire
        for (S, W) in ((0, 0), (7, 7), (15, 15), (0, 15), (15, 0)):
            s_cell = (S/NS+ds, (S+1)/NS-ds)
            w_cell = (W/NW+dw, (W+1)/NW-dw)
            for sd in (0, 1):
                P = 2*K+sd
                t_lo = t_gb if sd == 0 else t_gc
                t_hi = t_gc if sd == 0 else t_gb
                glo = node_face(P, P/n_planes, t_lo, s_cell, w_cell)
                ghi = node_face(P+1, (P+1)/n_planes, -t_hi, s_cell, w_cell)
                # The facing wall surfaces are AS BUILT, on their own footprints: the cathode
                # coat spans the full (0,1)^2, the haube lining the extrapolated cap footprint.
                # Both differ from the gas cell's, so pair_gap maps through (s,w).
                fg = (s_cell, w_cell)
                ff = ((0., 1.), (0., 1.))
                fv = ((-ds_conv, 1+ds_conv), (-dw_conv, 1+dw_conv))
                if sd == 0:
                    rec("gas-cavity eps",
                        pair_gap(glo, node_face(P, P/n_planes, GAP/2+AL+B, *fv), fg, fv), EPSC)
                    rec("gas-coat eps",
                        pair_gap(ghi, node_face(P+1, (P+1)/n_planes, -(AL/2+B), *ff), fg, ff), EPSI)
                else:
                    rec("gas-coat eps",
                        pair_gap(glo, node_face(P, P/n_planes, AL/2+B, *ff), fg, ff), EPSI)
                    rec("gas-cavity eps",
                        pair_gap(ghi, node_face(P+1, (P+1)/n_planes, -(GAP/2+AL+B), *fv), fg, fv), EPSC)
        # inter-cassette air gap
        if K+1 < n_planes//2:
            P = 2*K+2
            sc4, wc4 = (0., 1.), (0., 1.)
            rec("inter-cassette gap",
                pair_gap(node_face(P, P/n_planes, -GAP/2, sc4, wc4),
                         node_face(P, P/n_planes, GAP/2, sc4, wc4)), GAP)
    # ── Theorem 2 inputs: quad non-planarity delta, normal spread alpha vs the cached face
    # normal, lattice obliquity theta, and the resulting |T-dt|/dt bound. Measured for the
    # p-node quads (cathode + caps) and, separately, the side-wall bands (one per cassette).
    def quad_stats(q, n):
        pl = np.cross(q[1]-q[0], q[3]-q[0]); pl /= np.linalg.norm(pl)
        alpha = 0.
        for a in np.linspace(0, 1, 5):
            for b in np.linspace(0, 1, 5):
                da = (1-b)*(q[1]-q[0]) + b*(q[2]-q[3])
                db = (1-a)*(q[3]-q[0]) + a*(q[2]-q[1])
                nn = np.cross(da, db); nn /= np.linalg.norm(nn)
                alpha = max(alpha, np.degrees(np.arccos(min(1., abs(nn @ n)))))
        return abs(pl @ (q[2]-q[0])), alpha

    def obliq(n, D):
        return np.degrees(np.arccos(abs(n @ D) / np.linalg.norm(D)))

    def bound(th, al):
        al_rad = np.radians(al)
        return (np.tan(np.radians(th))*np.tan(al_rad) + .5*al_rad*al_rad) * 100

    nd = na = 0.; nth = []
    for P in range(n_planes+1):
        p = P/n_planes
        n = node_n(P)
        d, alpha = quad_stats([local(0, 0, p), local(1, 0, p), local(1, 1, p), local(0, 1, p)], n)
        nd, na = max(nd, d), max(na, alpha)
        nth += [obliq(n, local(i_s, i_w, 1.)-local(i_s, i_w, 0.)) for i_s in (0, 1) for i_w in (0, 1)]
    bd = ba = 0.; bth = []
    for K in range(n_planes//2):
        p0, p1 = 2*K/n_planes, (2*K+2)/n_planes
        for side in (0, 1):
            n = side_n(side, p0, p1)
            d, alpha = quad_stats([local(0, side, p0), local(1, side, p0),
                                   local(1, side, p1), local(0, side, p1)], n)
            bd, ba = max(bd, d), max(ba, alpha)
            bth += [obliq(n, local(s, 1., p)-local(s, 0., p))
                    for s in (0, 1) for p in (p0, p1)]
    theo[m] = (nd, na, min(nth), max(nth), bound(max(nth), na),
               bd, ba, max(bth), bound(max(bth), ba), flat)
    results[m] = worst

def row_tolerance(lab: str, nom: float) -> float:
    """Relative deviation this row may show, as a fraction of its nominal thickness.

    Wall and gap rows follow Theorem 2: the deviation is bounded by
    dt * (tan(theta)*tan(alpha) + alpha^2/2), so it scales with the offset distance and one
    relative gate (1%) holds at any clearance.

    The "eps" rows (gas <-> cathode coat, gas <-> haube lining) compare faces that span
    different areas (one voxel cell vs. the whole SUMO module), so between their corners they
    cut across the slightly curved surface differently; this ~0.9 nm difference does not
    scale with the clearance. They are gated on a fixed 10 nm absolute budget, expressed
    relative to the nominal for the table; the absolute check below uses the same budget.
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

# Every measured wall deviation must sit under its own type's analytic bound, and the
# Fact A residual (silently absorbed by CellAbout) must stay far below any wall thickness.
for m, w in results.items():
    nb, bb, fl = theo[m][4]/100, theo[m][8]/100, theo[m][9]
    for lab, (err, nom) in w.items():
        if "front/back" in lab:  # a z-extent: governed by Fact A, not by Theorem 2
            continue
        if "eps" in lab:
            # A gas face and the wall face it looks at span different areas, so between their
            # corners they cut across the slightly curved offset surface differently, and
            # Theorem 2's same-area bound does not apply. The clearance is exact along n_e;
            # only its projection on the local normal picks up that difference times alpha.
            # Gate the absolute deviation instead.
            if err*nom > 1e-5:
                print(f"! SUMO{m} {lab}: {err*nom*1e6:.2f} nm deviation exceeds 10 nm")
                fail = True
            continue
        lim = bb if "side wall" in lab else nb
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
