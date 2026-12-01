# -*- coding: utf-8 -*-
# =============================================================================
#  ONE-CASE VERSION (1 Dec 2026) of the validated parametric-study script
#  "Parametric_Study_I_Section.py".  The model code (geometry, material, lay-up,
#  mesh, boundary conditions, loads, job) is unchanged, line by line.  Changed:
#  the study loop is replaced by ONE job, set in the block "case to run" below,
#  and the eigenvalues are printed and written to <job>_eigenvalues.csv.
#  RUN:  abaqus cae noGUI=I_section_CS_Abaqus.py
#  Total axial load 1 N, so the first eigenvalue = P_cr [N].
# =============================================================================
"""
Linear (eigenvalue) buckling of a thin-walled I-section column.
Parametric study for Isotropic and Orthotropic (Sym1, Sym2, Unsym) cases
across different lengths and boundary conditions (SS, CC, CS).
"""

from abaqus import *
from abaqusConstants import *
from caeModules import *   # needed when run with  abaqus cae noGUI=...
import mesh
import regionToolset
import re
import os

# ============================================================================
#  1. GLOBAL PARAMETERS
# ============================================================================

# ---- Cross-section (Thin category) ----
WEB_HEIGHT    = 50.0     # h [mm]
FLANGE_WIDTH  = 20.0     # b [mm]
TOTAL_THICK   = 1.0      # t [mm]

# ---- Material Properties ----
CFRP_LAMINA   = (171400.0, 9080.0, 0.32, 5290.0, 5290.0, 2645.0)
ISO_ELASTIC   = (200000.0, 0.3)

# ---- Loading & Analysis ----
TOTAL_AXIAL_LOAD = 1.0   # [N]
COMPRESSION      = True
N_MODES          = 3
ELEMENT_CODE     = S4R
NUM_CPUS         = 1
SUBMIT           = True  
WORK_DIR         = None  # Set to your path if needed, e.g., r'C:\Aya\AbaqusRuns'

# ---- case to run (one job; the values of the Word file) ----
MATERIAL_TYPE = 'composite'   # 'composite' (CFRP plies below) or 'isotropic' (TOTAL_THICK)
PLIES     = [(45, 0.25), (-45, 0.25), (-45, 0.25), (45, 0.25)]   # (angle [deg], ply thickness [mm]); 0 deg = along the column (Sym1)
BC        = 'CS'      # 'SS' (both ends simply supported), 'CC' (both clamped), 'CS'
LENGTH    = 500.0     # L [mm], column length (global Z)
CASE_NAME = 'Sym1'    # used in the job name only


# ============================================================================
#  2. MODEL BUILD FUNCTION
# ============================================================================

def build_model(model_name, h, b, L, material_type, plies, bc_type):
    if model_name in mdb.models.keys():
        del mdb.models[model_name]
    mdl = mdb.Model(name=model_name, modelType=STANDARD_EXPLICIT)

    s = mdl.ConstrainedSketch(name='__profile__', sheetSize=10.0 * max(h, L))
    s.Line(point1=(-b / 2.0,  h / 2.0), point2=(b / 2.0,  h / 2.0))   
    s.Line(point1=(0.0, h / 2.0), point2=(0.0, -h / 2.0))             
    s.Line(point1=(-b / 2.0, -h / 2.0), point2=(b / 2.0, -h / 2.0))   

    p = mdl.Part(name='Part-1', dimensionality=THREE_D, type=DEFORMABLE_BODY)
    p.BaseShellExtrude(sketch=s, depth=L)
    del mdl.sketches['__profile__']

    geom = _pick_geometry(p, h, b, L)

    # --- NEW: Create a Datum CSYS where Axis-1 is along the column length (Z-axis) ---
    csys = p.DatumCsysByThreePoints(name='Longitudinal_CSYS', coordSysType=CARTESIAN, 
                                    origin=(0,0,0), point1=(0,0,1), point2=(1,0,0))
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
        p.SectionAssignment(region=p.sets['AllFaces'], sectionName='Iso_Shell_Section',
                            offset=0.0, offsetType=MIDDLE_SURFACE)
        # --- NEW: Assign the orientation to Isotropic walls as well to prevent the error ---
        p.MaterialOrientation(region=p.sets['AllFaces'], orientationType=SYSTEM, 
                              localCsys=csys_obj, axis=AXIS_3, angle=0.0)

    # --- Meshing ---
    seed_profile = 0.025 * h       
    seed_long    = 0.002 * L       
    
    p.setMeshControls(regions=geom['faces'], elemShape=QUAD, technique=STRUCTURED)
    p.seedEdgeBySize(edges=geom['profile_edges'], size=seed_profile, constraint=FINER)
    p.seedEdgeBySize(edges=geom['long_edges'], size=seed_long, constraint=FINER)
    p.setElementType(regions=(geom['faces'],),
                     elemTypes=(mesh.ElemType(elemCode=ELEMENT_CODE, elemLibrary=STANDARD),))
    p.generateMesh()

    a = mdl.rootAssembly
    a.DatumCsysByDefault(CARTESIAN)
    inst = a.Instance(name='Part-1-1', part=p, dependent=ON)
    ageom = _pick_geometry(inst, h, b, L)

    mdl.BuckleStep(name='Step-1', previous='Initial', numEigen=10, eigensolver=LANCZOS)
    mdl.FieldOutputRequest(name='F-Output-1', createStepName='Step-1', variables=('U',))

    perimeter = h + 2.0 * b
    _apply_bcs_and_loads(mdl, a, ageom, bc_type, L, perimeter)

    return mdl

def _pick_geometry(obj, h, b, L):
    hh, bh, Lh = h / 2.0, b / 2.0, L / 2.0
    f, e, v = obj.faces, obj.edges, obj.vertices

    faces = (f.findAt(((bh/2.0,  hh, Lh),)) +      
             f.findAt(((-bh/2.0, hh, Lh),)) +      
             f.findAt(((0.0, 0.0, Lh),)) +         
             f.findAt(((bh/2.0, -hh, Lh),)) +      
             f.findAt(((-bh/2.0, -hh, Lh),)))      

    long_edges = (e.findAt(((bh,   hh, Lh),)) +
                  e.findAt(((-bh,  hh, Lh),)) +
                  e.findAt(((bh,  -hh, Lh),)) +
                  e.findAt(((-bh, -hh, Lh),)))

    def end_edges(z):
        return (e.findAt(((bh/2.0,   hh, z),)) +   
                e.findAt(((-bh/2.0,  hh, z),)) +   
                e.findAt(((0.0,     0.0, z),)) +   
                e.findAt(((bh/2.0,  -hh, z),)) +   
                e.findAt(((-bh/2.0, -hh, z),)))    

    edges_bot = end_edges(0.0)
    edges_top = end_edges(L)

    return {
        'faces': faces, 'long_edges': long_edges, 
        'profile_edges': edges_bot + edges_top,
        'edges_bot': edges_bot, 'edges_top': edges_top,
        'vertex_bot': v.findAt(((0.0, hh, 0.0),)),
    }

def _create_layup(p, faces, plies, csys_obj, material='CFRP'):
    region = regionToolset.Region(faces=faces)
    layup = p.CompositeLayup(name='Layup-1', elementType=SHELL, offsetType=MIDDLE_SURFACE, symmetric=False)
    layup.Section(preIntegrate=ON, integrationRule=SIMPSON, thicknessType=UNIFORM)
    
    # --- NEW: Use the custom CSYS for the layup orientation ---
    layup.ReferenceOrientation(orientationType=SYSTEM, localCsys=csys_obj, 
                               additionalRotationType=ROTATION_NONE, angle=0.0, axis=AXIS_3)

    for i, (angle, thickness) in enumerate(plies):
        layup.CompositePly(suppressed=False, plyName='Ply-%d' % (i + 1), region=region, material=material,
                           thicknessType=SPECIFY_THICKNESS, thickness=thickness, orientationType=SPECIFY_ORIENT, 
                           orientationValue=angle, axis=AXIS_3, angle=0.0, numIntPoints=3)

def _apply_bcs_and_loads(mdl, a, ageom, bc_type, L, perimeter):
    a.Set(edges=ageom['edges_bot'], name='EndBottom_Edges')
    a.Set(edges=ageom['edges_top'], name='EndTop_Edges')
    a.Surface(side1Edges=ageom['edges_bot'], name='EndBottom_Surf')
    a.Surface(side1Edges=ageom['edges_top'], name='EndTop_Surf')
    a.Set(vertices=ageom['vertex_bot'], name='AxialAnchor')

    # نحدد قيمة الضغط المطلقة (1.0 نيوتن)
    P = abs(TOTAL_AXIAL_LOAD)
    
    # 1. Shell Edge Load acts like pressure. Positive magnitude = Pushing into the edge (Compression)
    q_compressive = P / perimeter
    
    # 2. Concentrated Force is a vector. To push the top edge down (-Z), it must be Negative
    cf_compressive = -P

    # ==== BOTTOM END (z = 0) ====
    if bc_type in ('CC', 'CS'):
        # Kinematic Coupling for Clamped End
        rp_bot = a.ReferencePoint(point=(0.0, 0.0, 0.0))
        a.Set(referencePoints=(a.referencePoints[rp_bot.id],), name='RP_Bot')
        mdl.Coupling(name='Coupling-Bot', controlPoint=a.sets['RP_Bot'], surface=a.surfaces['EndBottom_Surf'], 
                     influenceRadius=WHOLE_SURFACE, couplingType=KINEMATIC, u1=ON, u2=ON, u3=ON, ur1=ON, ur2=ON, ur3=ON)
        # Fully fixed RP
        mdl.DisplacementBC(name='BC-Bot-RP', createStepName='Step-1', region=a.sets['RP_Bot'], 
                           u1=0.0, u2=0.0, u3=0.0, ur1=0.0, ur2=0.0, ur3=0.0)
    else: # 'SS'
        # Edges fixed in U1, U2. U3 free. Vertex anchor to prevent rigid body motion.
        mdl.DisplacementBC(name='BC-Bot-Edges', createStepName='Step-1', region=a.sets['EndBottom_Edges'], u1=0.0, u2=0.0)
        mdl.DisplacementBC(name='BC-Axial-Anchor', createStepName='Step-1', region=a.sets['AxialAnchor'], u3=0.0)
        # Positive magnitude -> Pushes into the bottom edge (Compression)
        mdl.ShellEdgeLoad(name='Load-Bot', createStepName='Step-1', region=a.surfaces['EndBottom_Surf'], magnitude=q_compressive)


    # ==== TOP END (z = L) ====
    if bc_type == 'CC':
        # Kinematic Coupling for Clamped End
        rp_top = a.ReferencePoint(point=(0.0, 0.0, L))
        a.Set(referencePoints=(a.referencePoints[rp_top.id],), name='RP_Top')
        mdl.Coupling(name='Coupling-Top', controlPoint=a.sets['RP_Top'], surface=a.surfaces['EndTop_Surf'], 
                     influenceRadius=WHOLE_SURFACE, couplingType=KINEMATIC, u1=ON, u2=ON, u3=ON, ur1=ON, ur2=ON, ur3=ON)
        # Fixed U1, U2, and all rotations. U3 free for compression.
        mdl.DisplacementBC(name='BC-Top-RP', createStepName='Step-1', region=a.sets['RP_Top'], 
                           u1=0.0, u2=0.0, ur1=0.0, ur2=0.0, ur3=0.0)
        # Negative vector -> Pushes the top RP down (Compression)
        mdl.ConcentratedForce(name='Load-Top', createStepName='Step-1', region=a.sets['RP_Top'], cf3=cf_compressive)
        
    else: # 'SS' or 'CS' (Top is SS in both cases)
        # Edges fixed in U1, U2. U3 and rotations free.
        mdl.DisplacementBC(name='BC-Top-Edges', createStepName='Step-1', region=a.sets['EndTop_Edges'], u1=0.0, u2=0.0)
        # Positive magnitude -> Pushes into the top edge (Compression)
        mdl.ShellEdgeLoad(name='Load-Top', createStepName='Step-1', region=a.surfaces['EndTop_Surf'], magnitude=q_compressive)

# ============================================================================
#  3. JOB SUBMISSION & DATA EXTRACTION
# ============================================================================

def run_job(job_name):
    if job_name in mdb.jobs.keys(): del mdb.jobs[job_name]
    job = mdb.Job(name=job_name, model=job_name, numCpus=NUM_CPUS, memory=90, memoryUnits=PERCENTAGE)
    if SUBMIT:
        job.submit(consistencyChecking=OFF)
        job.waitForCompletion()

def read_pcr(job_name):
    from odbAccess import openOdb
    odb_path = job_name + '.odb'
    if not os.path.exists(odb_path): return None
    odb = openOdb(path=odb_path, readOnly=True)
    pcr = None
    try:
        step = odb.steps[odb.steps.keys()[0]]
        m = re.search(r'EigenValue\s*=\s*([-\dEe\.\+]+)', step.frames[1].description) # Frame 1 has Mode 1
        if m: pcr = float(m.group(1))
    finally:
        odb.close()
    return pcr


# ============================================================================
#  4. PARAMETRIC STUDY (Based on the provided Excel Table)
# ============================================================================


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
    job_name = 'I_%s_%s_L%d' % (name, BC, int(LENGTH))
    print("Building and running %s ..." % job_name)
    build_model(model_name=job_name, h=WEB_HEIGHT, b=FLANGE_WIDTH, L=LENGTH,
                material_type=MATERIAL_TYPE, plies=PLIES if MATERIAL_TYPE == 'composite' else None,
                bc_type=BC)
    run_job(job_name)
    if SUBMIT:
        report(job_name, read_eigenvalues(job_name))
