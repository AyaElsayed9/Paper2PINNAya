# -*- coding: utf-8 -*-
"""
Linear (eigenvalue) buckling of a thin-walled T-SECTION composite/isotropic
column.  Parametric study (Isotropic, Sym1, Sym2, Unsym) x (SS, CC, CS) x
lengths, printing the FIRST 10 EIGENVALUES per case so the true buckling mode
(local / global / distortional) can be identified and end-effect modes skipped.

T-section geometry (from the sketch):
  - top flange : horizontal, width b, at the top
  - web        : vertical, height h, hanging down from the flange mid-point
There is NO bottom flange (that is what distinguishes T from I).

Adapted from the validated I-section script (same BCs, same datum CSYS, same
layup logic).  Units: N, mm, MPa.
"""

from abaqus import *
from abaqusConstants import *
import mesh
import regionToolset
import re
import os

# ============================================================================
#  1. GLOBAL PARAMETERS
# ============================================================================

WEB_HEIGHT   = 50.0     # h  [mm]  (vertical web, hangs from the flange)
FLANGE_WIDTH = 20.0     # b  [mm]  (horizontal top flange)
TOTAL_THICK  = 1.0      # t  [mm]

CFRP_LAMINA  = (171400.0, 9080.0, 0.32, 5290.0, 5290.0, 2645.0)  # E1,E2,nu12,G12,G13,G23
ISO_ELASTIC  = (200000.0, 0.3)

TOTAL_AXIAL_LOAD = 1.0   # [N]
N_MODES          = 10    # <-- extract the first 10 eigenvalues
ELEMENT_CODE     = S4R
NUM_CPUS         = 1
SUBMIT           = True
WORK_DIR         = None  # e.g. r'C:\Aya\AbaqusRuns'


# ============================================================================
#  2. MODEL BUILD
# ============================================================================

def build_model(model_name, h, b, L, material_type, plies, bc_type):
    if model_name in mdb.models.keys():
        del mdb.models[model_name]
    mdl = mdb.Model(name=model_name, modelType=STANDARD_EXPLICIT)

    # --- T profile: top flange + web (NO bottom flange) ---
    s = mdl.ConstrainedSketch(name='__profile__', sheetSize=10.0 * max(h, b, L))
    s.Line(point1=(-b / 2.0, h / 2.0), point2=(b / 2.0, h / 2.0))   # top flange
    s.Line(point1=(0.0, h / 2.0), point2=(0.0, -h / 2.0))           # web (down)

    p = mdl.Part(name='Part-1', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    p.BaseShellExtrude(sketch=s, depth=L)
    del mdl.sketches['__profile__']

    geom = _pick_geometry(p, h, b, L)

    # datum CSYS: axis-1 along the column length (global Z)
    csys = p.DatumCsysByThreePoints(name='Longitudinal_CSYS',
                                    coordSysType=CARTESIAN, origin=(0, 0, 0),
                                    point1=(0, 0, 1), point2=(1, 0, 0))
    csys_obj = p.datums[csys.id]

    if material_type == 'composite':
        mdl.Material(name='CFRP')
        mdl.materials['CFRP'].Elastic(type=LAMINA, table=(CFRP_LAMINA,))
        _create_layup(p, geom['faces'], plies, csys_obj, material='CFRP')
    else:
        mdl.Material(name='Isotropic')
        mdl.materials['Isotropic'].Elastic(table=(ISO_ELASTIC,))
        mdl.HomogeneousShellSection(
            name='Iso_Shell_Section', material='Isotropic',
            thickness=TOTAL_THICK, thicknessType=UNIFORM,
            integrationRule=SIMPSON, numIntPts=5,
            idealization=NO_IDEALIZATION, poissonDefinition=DEFAULT,
            preIntegrate=OFF, temperature=GRADIENT, useDensity=OFF)
        p.Set(faces=geom['faces'], name='AllFaces')
        p.SectionAssignment(region=p.sets['AllFaces'],
                            sectionName='Iso_Shell_Section',
                            offset=0.0, offsetType=MIDDLE_SURFACE)
        p.MaterialOrientation(region=p.sets['AllFaces'], orientationType=SYSTEM,
                              localCsys=csys_obj, axis=AXIS_3, angle=0.0)

    # --- meshing ---
    seed_profile = 0.025 * h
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
    ageom = _pick_geometry(inst, h, b, L)

    mdl.BuckleStep(name='Step-1', previous='Initial', numEigen=N_MODES,
                   eigensolver=LANCZOS)
    mdl.FieldOutputRequest(name='F-Output-1', createStepName='Step-1',
                           variables=('U',))

    perimeter = h + b                    # T loaded perimeter = web + flange
    _apply_bcs_and_loads(mdl, a, ageom, bc_type, L, perimeter)
    return mdl


def _pick_geometry(obj, h, b, L):
    hh, bh, Lh = h / 2.0, b / 2.0, L / 2.0
    f, e, v = obj.faces, obj.edges, obj.vertices

    # two flange halves + the web  (3 faces)
    faces = (f.findAt(((bh / 2.0,  hh, Lh),)) +   # flange right half
             f.findAt(((-bh / 2.0, hh, Lh),)) +   # flange left half
             f.findAt(((0.0, 0.0, Lh),)))         # web

    # longitudinal edges: 2 flange tips + web bottom tip (free edges) + the
    # flange-web junction line
    long_edges = (e.findAt(((bh,  hh, Lh),)) +     # flange right tip
                  e.findAt(((-bh, hh, Lh),)) +     # flange left tip
                  e.findAt(((0.0, -hh, Lh),)) +    # web bottom tip
                  e.findAt(((0.0,  hh, Lh),)))     # flange-web junction

    def end_edges(z):
        return (e.findAt(((bh / 2.0,  hh, z),)) +   # flange right
                e.findAt(((-bh / 2.0, hh, z),)) +   # flange left
                e.findAt(((0.0, 0.0, z),)))         # web

    edges_bot = end_edges(0.0)
    edges_top = end_edges(L)

    return {
        'faces': faces, 'long_edges': long_edges,
        'profile_edges': edges_bot + edges_top,
        'edges_bot': edges_bot, 'edges_top': edges_top,
        # anchor at a real vertex: the flange-web junction at z=0
        'vertex_bot': v.findAt(((0.0, hh, 0.0),)),
    }


def _create_layup(p, faces, plies, csys_obj, material='CFRP'):
    region = regionToolset.Region(faces=faces)
    layup = p.CompositeLayup(name='Layup-1', elementType=SHELL,
                             offsetType=MIDDLE_SURFACE, symmetric=False)
    layup.Section(preIntegrate=ON, integrationRule=SIMPSON, thicknessType=UNIFORM)
    layup.ReferenceOrientation(orientationType=SYSTEM, localCsys=csys_obj,
                               additionalRotationType=ROTATION_NONE, angle=0.0,
                               axis=AXIS_3)
    for i, (angle, thickness) in enumerate(plies):
        layup.CompositePly(suppressed=False, plyName='Ply-%d' % (i + 1),
                           region=region, material=material,
                           thicknessType=SPECIFY_THICKNESS, thickness=thickness,
                           orientationType=SPECIFY_ORIENT, orientationValue=angle,
                           axis=AXIS_3, angle=0.0, numIntPoints=3)


def _apply_bcs_and_loads(mdl, a, ageom, bc_type, L, perimeter):
    a.Set(edges=ageom['edges_bot'], name='EndBottom_Edges')
    a.Set(edges=ageom['edges_top'], name='EndTop_Edges')
    a.Surface(side1Edges=ageom['edges_bot'], name='EndBottom_Surf')
    a.Surface(side1Edges=ageom['edges_top'], name='EndTop_Surf')
    a.Set(vertices=ageom['vertex_bot'], name='AxialAnchor')

    P = abs(TOTAL_AXIAL_LOAD)
    q_compressive = P / perimeter
    cf_compressive = -P

    Y_c = (WEB_HEIGHT * 0.0 + FLANGE_WIDTH * (WEB_HEIGHT / 2.0)) / (WEB_HEIGHT + FLANGE_WIDTH)

    # ==== BOTTOM END (z = 0) ====
    if bc_type in ('CC', 'CS'):
        rp_bot = a.ReferencePoint(point=(0.0, Y_c, 0.0))  # <--- الموضع المصحح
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
        rp_top = a.ReferencePoint(point=(0.0, Y_c, L))    # <--- الموضع المصحح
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
#  3. JOB SUBMISSION  (results are read visually from Abaqus/CAE)
# ============================================================================

def run_job(job_name):
    if job_name in mdb.jobs.keys():
        del mdb.jobs[job_name]
    job = mdb.Job(name=job_name, model=job_name, numCpus=NUM_CPUS,
                  memory=90, memoryUnits=PERCENTAGE)
    if SUBMIT:
        job.submit(consistencyChecking=OFF)
        job.waitForCompletion()


# ============================================================================
#  4. PARAMETRIC STUDY
# ============================================================================

if __name__ == '__main__':
    if WORK_DIR:
        os.chdir(WORK_DIR)

    STUDY_PLAN = [
        ('Isotropic', 'isotropic', None, ['SS', 'CC']),
        ('Sym1', 'composite', [(45, 0.25), (-45, 0.25), (-45, 0.25), (45, 0.25)], ['SS', 'CC', 'CS']),
        ('Sym2', 'composite', [(60, 0.25), (-30, 0.25), (-30, 0.25), (60, 0.25)], ['SS', 'CC']),
        ('Unsym', 'composite', [(0, 0.25), (30, 0.25), (60, 0.25), (90, 0.25)], ['SS', 'CC']),
    ]
    LENGTHS = [200.0, 500.0, 1000.0]

    print("================ STARTING T-SECTION PARAMETRIC STUDY ================")
    print("(each job requests %d eigenvalues; read them from the .odb in CAE)"
          % N_MODES)
    for mat_name, mat_type, plies, bcs in STUDY_PLAN:
        print("\n" + "#" * 60)
        print(">>> STARTING MATERIAL CASE: %s <<<" % mat_name)
        print("#" * 60)
        for bc in bcs:
            for L in LENGTHS:
                job_name = 'T_%s_%s_L%d' % (mat_name, bc, int(L))
                print("Building and Running: %s ..." % job_name)
                build_model(model_name=job_name, h=WEB_HEIGHT, b=FLANGE_WIDTH,
                            L=L, material_type=mat_type, plies=plies, bc_type=bc)
                run_job(job_name)
                print("  -> done: open %s.odb and read the eigenvalues" % job_name)
        print(">>> FINISHED MATERIAL CASE: %s <<<" % mat_name)
        print("#" * 60 + "\n")
