# -*- coding: utf-8 -*-
"""
Linear (eigenvalue) buckling of a thin-walled DOUBLE TOP-HAT STIFFENER ON A BASE PLATE composite/isotropic
column in ABAQUS (2017 or newer), one case per run.
RUN:  abaqus cae noGUI=Double_hat_SS_Abaqus.py

NEW SCRIPT (1 Dec 2026), NOT YET VALIDATED: written from the validated C-section
script (same element, mesh rule, material orientation, boundary conditions and
loads).  Run it once and compare with GBT before using its results.

Double top-hat: two identical hats side by side on one base plate (GBT code
shape 'dhat'):
  - base plate: horizontal, width 2a, from x = -a to x = +a (Y = 0)
  - hat centres at x = -a/2 and x = +a/2; each hat: legs from (cx +- a2/2, 0)
    to (cx +- a1/2, b), top width a1 at Y = b
  - feet (base outside the legs of each hat) = base + stiffener flange, one wall
    with the stacked lay-up (tb + ts); the two middle feet meet at x = 0 and are
    one wall here; inner bases = base only
All walls are modelled at their mid-lines (no offsets), as in the GBT code, so
the two models describe the same idealised cross-section.
Units: N, mm, MPa.  Total axial load 1 N, so the first eigenvalue = P_cr [N].
"""

from abaqus import *
from abaqusConstants import *
from caeModules import *   # needed when run with  abaqus cae noGUI=...
import mesh
import regionToolset
import re
import os

# ============================================================================
#  1. PARAMETERS  (change only this block; the values of the Word file)
# ============================================================================

BASE_A   = 50.0    # a  [mm], overall width of the base plate (of ONE hat; total base = 2a)
HEIGHT_B = 100.0   # b  [mm], height of the hat (base mid-line to top mid-line)
TOP_A1   = 20.0    # a1 [mm], top width (between the two top corners)
INNER_A2 = 30.0    # a2 [mm], inner base (between the two leg feet)
T_BASE   = 1.0     # tb [mm], base plate thickness (isotropic case)
T_STIFF  = 1.0     # ts [mm], hat stiffener thickness (isotropic case); feet = tb + ts

# ---- material (orthotropic CFRP ply / isotropic) ----
CFRP_LAMINA  = (171400.0, 9080.0, 0.32, 5290.0, 5290.0, 2645.0)  # E1,E2,nu12,G12,G13,G23 [MPa]
ISO_ELASTIC  = (200000.0, 0.3)                                    # E [MPa], nu

# ---- case to run ----
MATERIAL_TYPE = 'composite'   # 'composite' (CFRP plies below) or 'isotropic'
PLIES_BASE    = [(45, 0.25), (-45, 0.25), (-45, 0.25), (45, 0.25)]   # base plate (Sym1)
PLIES_STIFF   = [(45, 0.25), (-45, 0.25), (-45, 0.25), (45, 0.25)]   # hat stiffener (Sym1)
# (angle [deg], ply thickness [mm]); 0 deg = along the column.
# Feet = base plies first, then stiffener plies (the stiffener lies on the base).
BC            = 'SS'          # 'SS' (both ends simply supported), 'CC' (both clamped), 'CS'
LENGTH        = 500.0         # L [mm], column length (global Z)
CASE_NAME     = 'Sym1'        # used in the job name only

# ---- analysis ----
TOTAL_AXIAL_LOAD = 1.0   # [N]
N_MODES          = 10    # eigenvalues requested
ELEMENT_CODE     = S4R
NUM_CPUS         = 1
SUBMIT           = True
WORK_DIR         = None  # e.g. r'C:\AbaqusRuns'


# ============================================================================
#  2. CROSS-SECTION (walls at their mid-lines)
# ============================================================================

def section_walls():
    """List of walls (x0, y0, x1, y1, part); part selects the lay-up / thickness."""
    a, b, a1, a2 = BASE_A, HEIGHT_B, TOP_A1, INNER_A2
    w = []
    for cx in (-a / 2.0, a / 2.0):
        w += [(cx - a2 / 2.0, 0.0, cx + a2 / 2.0, 0.0, 'base'),
              (cx - a2 / 2.0, 0.0, cx - a1 / 2.0, b, 'stiffener'),
              (cx - a1 / 2.0, b, cx + a1 / 2.0, b, 'stiffener'),
              (cx + a1 / 2.0, b, cx + a2 / 2.0, 0.0, 'stiffener')]
    w += [(-a, 0.0, -a / 2.0 - a2 / 2.0, 0.0, 'foot'),               # outer left foot
          (-a / 2.0 + a2 / 2.0, 0.0, a / 2.0 - a2 / 2.0, 0.0, 'foot'),  # middle feet (one wall)
          (a / 2.0 + a2 / 2.0, 0.0, a, 0.0, 'foot')]                   # outer right foot
    return w


def anchor_vertex():
    return (-BASE_A / 2.0 - INNER_A2 / 2.0, 0.0)   # left leg foot of the left hat


ORIENT_FLAT_WALLS = True        # base walls: normal towards the stiffeners (+Y)


def _total(values):
    """Sum of a list (the Abaqus namespace replaces the built-in sum)."""
    out = 0.0
    for v in values:
        out += v
    return out


def _mid(w):
    return (0.5 * (w[0] + w[2]), 0.5 * (w[1] + w[3]))


def _vertices(walls):
    pts = []
    for w in walls:
        for q in ((w[0], w[1]), (w[2], w[3])):
            if not any(abs(q[0] - r[0]) < 1e-6 and abs(q[1] - r[1]) < 1e-6 for r in pts):
                pts.append(q)
    return pts


def _part_plies(part):
    """Ply list (angle, thickness) of a wall part (composite)."""
    if part == 'foot':
        return list(PLIES_BASE) + list(PLIES_STIFF)
    if part == 'base':
        return list(PLIES_BASE)
    return list(PLIES_STIFF)


def _part_thick(part):
    """Wall thickness of a wall part (isotropic)."""
    if part == 'foot':
        return T_BASE + T_STIFF
    if part == 'base':
        return T_BASE
    return T_STIFF


# ============================================================================
#  3. MODEL BUILD
# ============================================================================

def build_model(model_name, L, material_type, bc_type):
    walls = section_walls()
    if model_name in mdb.models.keys():
        del mdb.models[model_name]
    mdl = mdb.Model(name=model_name, modelType=STANDARD_EXPLICIT)

    size = max(max(abs(c) for w in walls for c in w[:4]), L)
    s = mdl.ConstrainedSketch(name='__profile__', sheetSize=10.0 * size)
    for w in walls:
        s.Line(point1=(w[0], w[1]), point2=(w[2], w[3]))
    p = mdl.Part(name='Part-1', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    p.BaseShellExtrude(sketch=s, depth=L)
    del mdl.sketches['__profile__']

    geom = _pick_geometry(p, walls, L)

    # datum CSYS: axis-1 along the column length (global Z)
    csys = p.DatumCsysByThreePoints(name='Longitudinal_CSYS',
                                    coordSysType=CARTESIAN, origin=(0, 0, 0),
                                    point1=(0, 0, 1), point2=(1, 0, 0))
    csys_obj = p.datums[csys.id]

    parts = []
    for w in walls:
        if w[4] not in parts:
            parts.append(w[4])
    if ORIENT_FLAT_WALLS:
        _orient_flat_walls(p, walls, L)
    if material_type == 'composite':
        mdl.Material(name='CFRP')
        mdl.materials['CFRP'].Elastic(type=LAMINA, table=(CFRP_LAMINA,))
        for k, part in enumerate(parts):
            _create_layup(p, geom['faces_of'][part], _part_plies(part), csys_obj,
                          name='Layup-%d-%s' % (k + 1, part), material='CFRP')
    else:
        mdl.Material(name='Isotropic')
        mdl.materials['Isotropic'].Elastic(table=(ISO_ELASTIC,))
        for k, part in enumerate(parts):
            sec = 'Iso_Shell_Section_%s' % part
            mdl.HomogeneousShellSection(
                name=sec, material='Isotropic',
                thickness=_part_thick(part), thicknessType=UNIFORM,
                integrationRule=SIMPSON, numIntPts=5,
                idealization=NO_IDEALIZATION, poissonDefinition=DEFAULT,
                preIntegrate=OFF, temperature=GRADIENT, useDensity=OFF)
            p.Set(faces=geom['faces_of'][part], name='Faces_%s' % part)
            p.SectionAssignment(region=p.sets['Faces_%s' % part], sectionName=sec,
                                offset=0.0, offsetType=MIDDLE_SURFACE)
            p.MaterialOrientation(region=p.sets['Faces_%s' % part], orientationType=SYSTEM,
                                  localCsys=csys_obj, axis=AXIS_3, angle=0.0)

    # --- meshing (same rule as the validated scripts) ---
    seed_profile = 0.025 * HEIGHT_B
    seed_long    = 0.002 * L
    p.setMeshControls(regions=geom['faces'], elemShape=QUAD, technique=STRUCTURED)
    p.seedEdgeBySize(edges=geom['profile_edges'], size=seed_profile, constraint=FINER)
    p.seedEdgeBySize(edges=geom['long_edges'], size=seed_long, constraint=FINER)
    p.setElementType(regions=(geom['faces'],),
                     elemTypes=(mesh.ElemType(elemCode=ELEMENT_CODE,
                                              elemLibrary=STANDARD),))
    p.generateMesh()

    a = mdl.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)
    inst = a.Instance(name='Part-1-1', part=p, dependent=ON)
    ageom = _pick_geometry(inst, walls, L)

    mdl.BuckleStep(name='Step-1', previous='Initial', numEigen=N_MODES,
                   eigensolver=LANCZOS)
    mdl.FieldOutputRequest(name='F-Output-1', createStepName='Step-1',
                           variables=('U',))

    perimeter = _total([((w[2] - w[0]) ** 2 + (w[3] - w[1]) ** 2) ** 0.5 for w in walls])
    _apply_bcs_and_loads(mdl, a, ageom, bc_type, L, perimeter, walls)
    return mdl


def _pick_geometry(obj, walls, L):
    f, e, v = obj.faces, obj.edges, obj.vertices
    Lh = L / 2.0
    faces = None
    faces_of = {}
    for w in walls:
        mx, my = _mid(w)
        fw = f.findAt(((mx, my, Lh),))
        faces = fw if faces is None else faces + fw
        faces_of[w[4]] = fw if w[4] not in faces_of else faces_of[w[4]] + fw
    long_edges = None
    for q in _vertices(walls):
        ew = e.findAt(((q[0], q[1], Lh),))
        long_edges = ew if long_edges is None else long_edges + ew

    def end_edges(z):
        out = None
        for w in walls:
            mx, my = _mid(w)
            ew = e.findAt(((mx, my, z),))
            out = ew if out is None else out + ew
        return out

    edges_bot = end_edges(0.0)
    edges_top = end_edges(L)
    q0 = anchor_vertex()
    return {
        'faces': faces, 'faces_of': faces_of, 'long_edges': long_edges,
        'profile_edges': edges_bot + edges_top,
        'edges_bot': edges_bot, 'edges_top': edges_top,
        'vertex_bot': v.findAt(((q0[0], q0[1], 0.0),)),
    }


def _orient_flat_walls(p, walls, L):
    """Make the shell normal of every base wall (Y = 0) point to +Y (towards the
    stiffener), so that the first ply of a lay-up is the lowest one, as in the
    GBT code (foot = base plies first, then stiffener plies)."""
    Lh = L / 2.0
    for w in walls:
        if abs(w[1]) > 1e-9 or abs(w[3]) > 1e-9:      # only the walls of the base (Y = 0)
            continue
        mx, my = _mid(w)
        try:
            face = p.faces.findAt(((mx, my, Lh),))[0]
            n = face.getNormal()
            if n[1] < 0.0:
                p.flipNormal(regions=regionToolset.Region(faces=p.faces.findAt(((mx, my, Lh),))))
        except Exception as exc:
            print("  note: could not check the normal of wall %s (%s)" % (w[4], str(exc)))


def _create_layup(p, faces, plies, csys_obj, name='Layup-1', material='CFRP'):
    region = regionToolset.Region(faces=faces)
    layup = p.CompositeLayup(name=name, elementType=SHELL,
                             offsetType=MIDDLE_SURFACE, symmetric=False)
    layup.Section(preIntegrate=ON, integrationRule=SIMPSON, thicknessType=UNIFORM)
    layup.ReferenceOrientation(orientationType=SYSTEM, localCsys=csys_obj,
                               additionalRotationType=ROTATION_NONE, angle=0.0,
                               axis=AXIS_3)
    for i, (angle, thickness) in enumerate(plies):
        layup.CompositePly(suppressed=False, plyName='%s-Ply-%d' % (name, i + 1),
                           region=region, material=material,
                           thicknessType=SPECIFY_THICKNESS, thickness=thickness,
                           orientationType=SPECIFY_ORIENT, orientationValue=angle,
                           axis=AXIS_3, angle=0.0, numIntPoints=3)


def _apply_bcs_and_loads(mdl, a, ageom, bc_type, L, perimeter, walls):
    a.Set(edges=ageom['edges_bot'], name='EndBottom_Edges')
    a.Set(edges=ageom['edges_top'], name='EndTop_Edges')
    a.Surface(side1Edges=ageom['edges_bot'], name='EndBottom_Surf')
    a.Surface(side1Edges=ageom['edges_top'], name='EndTop_Surf')
    a.Set(vertices=ageom['vertex_bot'], name='AxialAnchor')

    P = abs(TOTAL_AXIAL_LOAD)
    q_compressive = P / perimeter           # uniform line load on all end edges
    cf_compressive = -P

    # centroid of the mid-lines (length x thickness weighted), for the end plates
    sw = sx = sy = 0.0
    for w in walls:
        lw = ((w[2] - w[0]) ** 2 + (w[3] - w[1]) ** 2) ** 0.5
        tw = (_total([t for _a, t in _part_plies(w[4])]) if MATERIAL_TYPE == 'composite'
              else _part_thick(w[4]))
        mx, my = _mid(w)
        sw += lw * tw; sx += lw * tw * mx; sy += lw * tw * my
    X_c, Y_c = sx / sw, sy / sw

    # ==== BOTTOM END (z = 0) ====
    if bc_type in ('CC', 'CS'):
        rp_bot = a.ReferencePoint(point=(X_c, Y_c, 0.0))
        a.Set(referencePoints=(a.referencePoints[rp_bot.id],), name='RP_Bot')
        mdl.Coupling(name='Coupling-Bot', controlPoint=a.sets['RP_Bot'],
                     surface=a.surfaces['EndBottom_Surf'],
                     influenceRadius=WHOLE_SURFACE, couplingType=KINEMATIC,
                     u1=ON, u2=ON, u3=ON, ur1=ON, ur2=ON, ur3=ON)
        mdl.DisplacementBC(name='BC-Bot-RP', createStepName='Step-1',
                           region=a.sets['RP_Bot'],
                           u1=0.0, u2=0.0, u3=0.0, ur1=0.0, ur2=0.0, ur3=0.0)
    else:  # 'SS'
        mdl.DisplacementBC(name='BC-Bot-Edges', createStepName='Step-1',
                           region=a.sets['EndBottom_Edges'], u1=0.0, u2=0.0)
        mdl.DisplacementBC(name='BC-Axial-Anchor', createStepName='Step-1',
                           region=a.sets['AxialAnchor'], u3=0.0)
        mdl.ShellEdgeLoad(name='Load-Bot', createStepName='Step-1',
                          region=a.surfaces['EndBottom_Surf'],
                          magnitude=q_compressive)

    # ==== TOP END (z = L) ====
    if bc_type == 'CC':
        rp_top = a.ReferencePoint(point=(X_c, Y_c, L))
        a.Set(referencePoints=(a.referencePoints[rp_top.id],), name='RP_Top')
        mdl.Coupling(name='Coupling-Top', controlPoint=a.sets['RP_Top'],
                     surface=a.surfaces['EndTop_Surf'],
                     influenceRadius=WHOLE_SURFACE, couplingType=KINEMATIC,
                     u1=ON, u2=ON, u3=ON, ur1=ON, ur2=ON, ur3=ON)
        mdl.DisplacementBC(name='BC-Top-RP', createStepName='Step-1',
                           region=a.sets['RP_Top'],
                           u1=0.0, u2=0.0, ur1=0.0, ur2=0.0, ur3=0.0)
        mdl.ConcentratedForce(name='Load-Top', createStepName='Step-1',
                              region=a.sets['RP_Top'], cf3=cf_compressive)
    else:  # 'SS' or 'CS'
        mdl.DisplacementBC(name='BC-Top-Edges', createStepName='Step-1',
                           region=a.sets['EndTop_Edges'], u1=0.0, u2=0.0)
        mdl.ShellEdgeLoad(name='Load-Top', createStepName='Step-1',
                          region=a.surfaces['EndTop_Surf'],
                          magnitude=q_compressive)


# ============================================================================
#  4. JOB SUBMISSION AND RESULTS
# ============================================================================

def run_job(job_name):
    if job_name in mdb.jobs.keys():
        del mdb.jobs[job_name]
    job = mdb.Job(name=job_name, model=job_name, numCpus=NUM_CPUS,
                  memory=90, memoryUnits=PERCENTAGE)
    if SUBMIT:
        job.submit(consistencyChecking=OFF)
        job.waitForCompletion()


def read_eigenvalues(job_name):
    """All eigenvalues of the buckling step (= P_cr of each mode in N, since the
    total axial load is 1 N)."""
    from odbAccess import openOdb
    odb_path = job_name + '.odb'
    if not os.path.exists(odb_path):
        return []
    odb = openOdb(path=odb_path, readOnly=True)
    eig = []
    try:
        step = odb.steps[list(odb.steps.keys())[0]]
        for fr in step.frames:
            m = re.search(r'EigenValue\s*=\s*([-\dEe\.\+]+)', fr.description)
            if m:
                eig.append(float(m.group(1)))
    finally:
        odb.close()
    return eig


def report(job_name, eig):
    """Print the eigenvalues and write them to <job_name>_eigenvalues.csv."""
    print("=" * 60)
    if not eig:
        print(" %s: no eigenvalues found (see the .msg/.dat files)" % job_name)
    else:
        print(" %s:  P_cr = %.4f N   (mode 1)" % (job_name, eig[0]))
        for k, ev in enumerate(eig):
            print("   mode %2d   eigenvalue = P_cr = %.4f N" % (k + 1, ev))
        with open(job_name + '_eigenvalues.csv', 'w') as f:
            f.write("mode,eigenvalue_Pcr_N\n")
            for k, ev in enumerate(eig):
                f.write("%d,%.6f\n" % (k + 1, ev))
        print(" written: %s" % os.path.abspath(job_name + '_eigenvalues.csv'))
    print("=" * 60)


if __name__ == '__main__':
    if WORK_DIR:
        os.chdir(WORK_DIR)
    name = CASE_NAME if MATERIAL_TYPE == 'composite' else 'Isotropic'
    job_name = 'DHAT_%s_%s_L%d' % (name, BC, int(LENGTH))
    print("Building and running %s ..." % job_name)
    build_model(model_name=job_name, L=LENGTH, material_type=MATERIAL_TYPE, bc_type=BC)
    run_job(job_name)
    if SUBMIT:
        report(job_name, read_eigenvalues(job_name))
