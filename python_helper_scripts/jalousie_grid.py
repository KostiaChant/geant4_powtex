"""
jalousie_grid.py
----------------
Pure-Python port of the Mantel Jalousie voxel-grid geometry.
All quantities are in mm (matching the C++ Geant4 source).

Mirrors:
  include/DetectorConfig.hh          (MantelConfig defaults)
  src/mantel/MantelDetectorBuilder.cc (derivation chain + placement arrays)
  src/JalousieVoxelGrid.cc           (GLx1/GLx2/GLy1/GLy2/GLz loop)
  src/mantel/MantelLookupTableWriter.cc (row format only -- since 2026-08-13 the writer
                                         formats records and computes no geometry; the
                                         world centres come from the builder's own
                                         G4Transform3D composition, mirrored here)
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


# ---------------------------------------------------------------------------
# Unit helpers (match Geant4 internal units: mm = 1, deg -> rad)
# ---------------------------------------------------------------------------
MM = 1.0
CM = 10.0
UM = 1e-3        # micrometre in mm
DEG = math.pi / 180.0   # radians per degree


# ---------------------------------------------------------------------------
# Configuration (mirrors MantelConfig in include/DetectorConfig.hh)
# ---------------------------------------------------------------------------
@dataclass
class MantelConfig:
    # Material thicknesses
    Bthick: float = 1.1 * UM       # boron converter thickness [mm]
    Althick: float = 300.0 * UM    # aluminium cathode thickness [mm]

    # Shield and orientation
    shieldz: float = 5.0 / 2 * CM  # boron shielding half-length [mm]
    tilt_theta: float = -10.0       # inclination angle [degrees, stored bare]

    # Segment/module layout
    nM: int = 8                    # segments per module
    # Mirrors a visualisation/debugging knob: the IDF value is 29, and the C++
    # default is changed freely per experiment.  Pass it explicitly rather than
    # tracking whatever DetectorConfig.hh currently holds.
    no_modulesM: int = 2           # FULL ring: modules around beam axis
    n_stripsM: int = 192           # strips per segment (full, mirrored)
    n_wiresM: int = 16             # wire layers per segment depth
    # Contiguous slice of the module ring actually built, mirroring
    # MantelConfig::module_first / module_count.  module_count == 0 means all
    # no_modulesM.  Module numbers stay ABSOLUTE, so a windowed grid and a full one
    # agree row for row on the modules they share.
    module_first: int = 0
    module_count: int = 0

    # Distance and angular pitch
    dist_det: float = 800.0 * MM   # sample-to-segment reference distance [mm]
    init_angleM: float = -54.2827  # module ring start angle [degrees, stored bare]
    dthetaM: float = 0.469 * DEG   # angular pitch between strips [radians]

    # Clearances
    margin: float = 10.0 * MM
    marginz: float = 3.0 * MM
    margintb: float = 1.5 * MM
    seg_dist: float = 0.2 * MM


# ---------------------------------------------------------------------------
# Main grid class
# ---------------------------------------------------------------------------
class JalousieGrid:
    """
    Reproduces all geometry arrays from MantelDetectorBuilder.cc
    and JalousieVoxelGrid.cc.  All values in mm.

    After construction the following attributes are available:

    Derived scalars
    ---------------
    theta_x, theta_y  : wall taper angles [rad]
    Bz, Gz            : half-depths along segment axis [mm]
    Gx1, Gx2          : gas half-widths (strip direction) at near/far face [mm]
    xx1, xx2          : active gas half-widths after cathode layers [mm]
    ixx               : wire pitch [mm]
    izz               : voxel depth (full, = 2*GLz) [mm]
    st_angle          : angular spacing between segments [deg]
    segX[i], segY[i]  : segment centres in module frame (1-indexed) [mm]
    voxelXXM[j]       : radial offset of wire layer j centre (1-indexed) [mm]
    voxelYYM[j]       : gas half-width sum at strip-1, wire j (1-indexed) [mm]
    voxelZZM[k][j]    : strip-centre z in segment frame (1-indexed both) [mm]
    voxelYu, voxelYd  : upper/lower bank offsets [mm]

    Per-voxel arrays (1-indexed: i=strip 1..n_stripsM/2, j=wire 1..n_wiresM)
    -------------------------------------------------------------------------
    GLy1[i,j], GLy2[i,j]  : G4Trap pDy1/pDy2 half-lengths at near/far face
    gas_thick1/2[i,j]     : thickness of the placed TOP-bank gas voxel at near/far
                            face, i.e. GLy1/GLy2 after the cathode cut (= + CathSubstrX1)
    gas_thick1/2_bottom   : the same for the BOTTOM bank, which is cut at a different
                            plane and so keeps one Bthick (1.1 um) more gas
    GLx1[i,j], GLx2[i,j]  : full strip-arc spans at near/far face
    """

    def __init__(self, cfg: MantelConfig | None = None):
        self.cfg = cfg or MantelConfig()
        self._build()

    def _build(self):
        cfg = self.cfg

        # ------------------------------------------------------------------
        # 1.  Outer Al haube half-dimensions (MantelDetectorBuilder::Construct)
        # ------------------------------------------------------------------
        Aly1 = 1719.2 / 2     # mm
        Aly2 = 2316.0 / 2     # mm
        Alz  = 255.0  / 2     # mm
        Alx1 = 15.2   / 2     # mm
        Alx2 = 22.8   / 2     # mm

        theta_y = math.atan((Aly2 - Aly1) / 2 / Alz)
        theta_x = math.atan((Alx2 - Alx1) / 2 / Alz)
        self.theta_x = theta_x
        self.theta_y = theta_y
        self.Alz = Alz
        self.Alx1 = Alx1
        self.Alx2 = Alx2
        self.Aly1 = Aly1
        self.Aly2 = Aly2

        # ------------------------------------------------------------------
        # 2.  B-converter and gas layers (MantelDetectorBuilder.cc:54-67)
        # ------------------------------------------------------------------
        Bz  = Alz  - cfg.Althick
        Bx1 = Alx1 - cfg.Althick / math.cos(theta_x)
        Bx2 = Alx2 - cfg.Althick / math.cos(theta_x)

        Gz  = Bz  - cfg.Bthick
        Gx1 = Bx1 - cfg.Bthick / math.cos(theta_x)
        Gx2 = Bx2 - cfg.Bthick / math.cos(theta_x)

        self.Bz  = Bz
        self.Gz  = Gz
        self.Gx1 = Gx1
        self.Gx2 = Gx2

        # ------------------------------------------------------------------
        # 3.  Cathode dimensions (MantelDetectorBuilder.cc:121-124)
        # ------------------------------------------------------------------
        CathSubstrX1 = cfg.Althick / 2
        CathSubstrX2 = cfg.Althick / 2
        CathConvX1   = cfg.Bthick  / 2
        CathConvX2   = cfg.Bthick  / 2

        # ------------------------------------------------------------------
        # 4.  Active gas widths and wire/voxel pitches
        #     (MantelDetectorBuilder.cc:153-156)
        # ------------------------------------------------------------------
        xx1 = Gx1 - 2 * CathConvX1 - 3 * CathSubstrX1
        xx2 = Gx2 - 2 * CathConvX2 - 3 * CathSubstrX2
        ixx = (xx2 - xx1) / 2 / cfg.n_wiresM   # wire pitch [mm]
        izz = 2 * Gz / cfg.n_wiresM - 0.1       # voxel full depth [mm]

        self.xx1 = xx1
        self.xx2 = xx2
        self.ixx = ixx
        self.izz = izz

        # ------------------------------------------------------------------
        # 5.  Per-voxel trapezoid arrays
        #     (JalousieVoxelGrid.cc:64-68, loop i=1..n/2, j=1..n_wires)
        # ------------------------------------------------------------------
        n_half = cfg.n_stripsM // 2    # 96
        nw     = cfg.n_wiresM           # 16
        dtheta = cfg.dthetaM            # rad

        # 1-indexed: GLy1[i,j], shape (n_half+1, nw+1), index 0 unused
        GLy1 = np.zeros((n_half + 1, nw + 1))
        GLy2 = np.zeros_like(GLy1)
        GLx1 = np.zeros_like(GLy1)
        GLx2 = np.zeros_like(GLy1)

        for i in range(1, n_half + 1):
            for j in range(1, nw + 1):
                GLy1[i, j] = xx1 + (j - 1) * ixx
                GLy2[i, j] = xx1 +  j      * ixx
                GLx1[i, j] = (cfg.dist_det + (j - 1) * izz) * (
                    math.tan(i * dtheta) - math.tan((i - 1) * dtheta))
                GLx2[i, j] = (cfg.dist_det +  j      * izz) * (
                    math.tan(i * dtheta) - math.tan((i - 1) * dtheta))

        self.GLy1 = GLy1
        self.GLy2 = GLy2
        self.GLx1 = GLx1
        self.GLx2 = GLx2

        # GLy1/GLy2 are the G4Trap pDy1/pDy2 *half*-lengths, so the raw trapezoid
        # spans -GLy1..+GLy1 and straddles the central cathode.  JalousieVoxelGrid.cc
        # then subtracts a box to keep one bank, which makes the gas voxel that is
        # actually placed thicker than GLy1.
        # (JalousieVoxelGrid.cc:60,99 + MantelDetectorBuilder.cc:141-142.)
        #
        # The two banks are not cut at the same plane.  The cut box has y half-length
        # Gx1, so its offset fixes the surviving face:
        #   top    T14t = (0, -Gx1 - CathSubstrX1, 0)               -> cut at -CathSubstrX1
        #   bottom T14b = (0,  Gx1 + 2*CathConvX1 + CathSubstrX1, 0) -> cut at +2*CathConvX1 + CathSubstrX1
        # so the bottom bank keeps one Bthick (= 2*CathConvX1) more gas than the top.
        self.CathSubstrX1 = CathSubstrX1
        self.gas_thick1 = GLy1 + CathSubstrX1   # top-bank voxel thickness at the near face
        self.gas_thick2 = GLy2 + CathSubstrX1   # top-bank voxel thickness at the far face
        self.gas_thick1_bottom = self.gas_thick1 + cfg.Bthick
        self.gas_thick2_bottom = self.gas_thick2 + cfg.Bthick

        # ------------------------------------------------------------------
        # 6.  Voxel-placement arrays
        #     (MantelDetectorBuilder.cc:242-265)
        # ------------------------------------------------------------------
        voxelYu = 2 * CathConvX1 + 2 * CathSubstrX1  # upper bank offset
        voxelYd = 4 * CathConvX1 + 2 * CathSubstrX1  # lower bank offset
        self.voxelYu = voxelYu
        self.voxelYd = voxelYd

        # 1-indexed arrays
        voxelXXM = np.zeros(nw + 1)
        voxelYYM = np.zeros(nw + 1)
        voxelZZM = np.zeros((n_half + 1, nw + 1))

        for j in range(1, nw + 1):
            voxelXXM[j] = cfg.Althick + cfg.Bthick + (j - 1) * izz + izz / 2
            voxelYYM[j] = GLy1[1, j] + GLy2[1, j]
            voxelZZM[1, j] = 0.5 * GLx2[1, j]

        for j in range(1, nw + 1):
            for vox in range(1, n_half):        # vox = 1 .. n_half-1
                voxelZZM[vox + 1, j] = voxelZZM[vox, j] + GLx2[vox + 1, j]

        self.voxelXXM = voxelXXM
        self.voxelYYM = voxelYYM
        self.voxelZZM = voxelZZM

        # ------------------------------------------------------------------
        # 7.  Segment placement (MantelDetectorBuilder.cc:296-325)
        # ------------------------------------------------------------------
        # Sum of the parts actually placed: two gas banks, the central cathode between
        # them, and the two haube walls outside.
        gas_bank_top = GLy1[1, nw] + CathSubstrX1
        gas_bank_bottom = gas_bank_top + cfg.Bthick
        central_cathode = cfg.Althick + 2 * cfg.Bthick
        haube_walls = 2 * (cfg.Althick + cfg.Bthick)
        distY_seg = gas_bank_top + gas_bank_bottom + central_cathode + haube_walls
        seg_middle = cfg.dist_det + Alz + cfg.shieldz
        # A segment is a wedge (2*Alx1 = 15.2 mm thick inside, 2*Alx2 = 22.8 mm outside),
        # so the OUTER radius is what limits the pitch; measuring the fit at seg_middle
        # allows a pitch that overlaps further out.  distY_seg is kept above because the
        # notebook reports it, but it no longer enters the pitch.
        r_outer = cfg.dist_det + 2 * Alz
        seg_thick_outer = 2 * Alx2
        st_angle = math.asin((seg_thick_outer + cfg.seg_dist) / r_outer) * 180 / math.pi

        self.distY_seg = distY_seg
        self.seg_middle = seg_middle
        self.st_angle   = st_angle  # degrees

        segX = np.zeros(cfg.nM + 1)
        segY = np.zeros(cfg.nM + 1)
        for i in range(1, cfg.nM + 1):
            segX[i] = cfg.dist_det * math.cos((i - 1) * st_angle * math.pi / 180)
            segY[i] = cfg.dist_det * math.sin((i - 1) * st_angle * math.pi / 180)

        self.segX = segX
        self.segY = segY

    # -----------------------------------------------------------------------
    # Public helpers
    # -----------------------------------------------------------------------

    def world_centers(self) -> np.ndarray:
        """
        Return the world voxel-center coordinates as a structured numpy array,
        mirroring the transform composition in MantelDetectorBuilder.cc: the world
        centre is Rz(angM) @ (Rz(ang) @ TGL + segment offset), the same product
        G4AssemblyVolume performs. MantelLookupTableWriter.cc only formats.

        Returns
        -------
        ndarray of shape (N, 9), columns:
          det_id, sector, modseg (100*md+seg), wire, strip, counter, vx, vy, vz
        All positions in mm.
        """
        cfg = self.cfg
        n_half = cfg.n_stripsM // 2
        module_angle = cfg.nM * self.st_angle   # degrees
        module_count = cfg.module_count or cfg.no_modulesM   # 0 = all

        records = []

        # TGL as the builder sets it: y is the bank offset, z the strip position.
        for quadrant, sign_z, transverse in [
            (1, +1, self.voxelYu),    # top-left
            (2, -1, self.voxelYu),    # top-right
            (3, +1, -self.voxelYd),   # bottom-left
            (4, -1, -self.voxelYd),   # bottom-right
        ]:
            # md is the absolute 1-based module number, as copyMod is in the builder.
            for md in range(cfg.module_first + 1,
                            cfg.module_first + module_count + 1):
                angM  = (md - 1) * module_angle + cfg.init_angleM
                mZ_s  = math.sin(angM * math.pi / 180)
                mZ_c  = math.cos(angM * math.pi / 180)

                for i in range(1, cfg.nM + 1):
                    ang    = (i - 1) * self.st_angle - cfg.tilt_theta
                    segZ_s = math.sin(ang * math.pi / 180)
                    segZ_c = math.cos(ang * math.pi / 180)

                    for j in range(1, cfg.n_wiresM + 1):
                        sx_base = (self.segX[i] +
                                   self.voxelXXM[j] * segZ_c - transverse * segZ_s)
                        sy_base = (self.segY[i] +
                                   self.voxelXXM[j] * segZ_s + transverse * segZ_c)

                        for k in range(1, n_half + 1):
                            sz = sign_z * self.voxelZZM[k, j]
                            vx = sx_base * mZ_c - sy_base * mZ_s
                            vy = sx_base * mZ_s + sy_base * mZ_c
                            vz = sz
                            records.append((7, 1, 100 * md + i, j, k, quadrant,
                                            vx, vy, vz))

        return np.array(records,
                        dtype=[('det_id', 'i4'), ('sector', 'i4'),
                               ('modseg', 'i4'), ('wire', 'i4'), ('strip', 'i4'),
                               ('counter', 'i4'),
                               ('vx', 'f8'), ('vy', 'f8'), ('vz', 'f8')])
