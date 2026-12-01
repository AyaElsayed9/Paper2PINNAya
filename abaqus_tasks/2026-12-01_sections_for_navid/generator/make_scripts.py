"""Generate the eight one-case Abaqus scripts for Navid (1 Dec 2026).

C, T, I, Z, RHS: Aya's validated parametric-study scripts; the model code is kept
byte for byte, only (1) a header, (2) a 'case to run' block and (3) a results
reader are added and the study loop is replaced by one job.
L, single hat, double hat: new scripts from new_template.py (not yet validated).
"""
import os, re

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out_py")
os.makedirs(OUT, exist_ok=True)

SYM1 = "[(45, 0.25), (-45, 0.25), (-45, 0.25), (45, 0.25)]"

READ_EIG = '''def read_eigenvalues(job_name):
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
            m = re.search(r'EigenValue\\s*=\\s*([-\\dEe\\.\\+]+)', fr.description)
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
            f.write("mode,eigenvalue_Pcr_N\\n")
            for k, ev in enumerate(eig):
                f.write("%d,%.6f\\n" % (k + 1, ev))
        print(" written: %s" % os.path.abspath(job_name + '_eigenvalues.csv'))
    print("=" * 60)'''

CASE_BLOCK = '''
# ---- case to run (one job; the values of the Word file) ----
MATERIAL_TYPE = 'composite'   # 'composite' (CFRP plies below) or 'isotropic' (TOTAL_THICK)
PLIES     = %s   # (angle [deg], ply thickness [mm]); 0 deg = along the column (Sym1)
BC        = 'SS'      # 'SS' (both ends simply supported), 'CC' (both clamped), 'CS'
LENGTH    = 500.0     # L [mm], column length (global Z)
CASE_NAME = 'Sym1'    # used in the job name only
''' % SYM1


def main_block(prefix, call):
    return '''    if WORK_DIR:
        os.chdir(WORK_DIR)
    name = CASE_NAME if MATERIAL_TYPE == 'composite' else 'Isotropic'
    job_name = '%s_%%s_%%s_L%%d' %% (name, BC, int(LENGTH))
    print("Building and running %%s ..." %% job_name)
    %s
    run_job(job_name)
    if SUBMIT:
        report(job_name, read_eigenvalues(job_name))
''' % (prefix, call)


HEADER_OLD = '''# =============================================================================
#  ONE-CASE VERSION (1 Dec 2026) of the validated parametric-study script
#  "Parametric_Study_%s.py".  The model code (geometry, material, lay-up,
#  mesh, boundary conditions, loads, job) is unchanged, line by line.  Changed:
#  the study loop is replaced by ONE job, set in the block "case to run" below,
#  and the eigenvalues are printed and written to <job>_eigenvalues.csv.
#  RUN:  abaqus cae noGUI=%s
#  Total axial load 1 N, so the first eigenvalue = P_cr [N].
# =============================================================================
'''

OLD = [  # (key, original file, original name, out file, prefix, build call)
    ("C", "C.py", "C_Section", "C_section_Abaqus.py", "C",
     "build_model(model_name=job_name, h=WEB_HEIGHT, b=FLANGE_WIDTH, L=LENGTH,\n"
     "                material_type=MATERIAL_TYPE, plies=PLIES if MATERIAL_TYPE == 'composite' else None,\n"
     "                bc_type=BC)"),
    ("T", "T.py", "T_Section", "T_section_Abaqus.py", "T", None),
    ("I", "I.py", "I_Section", "I_section_Abaqus.py", "I", None),
    ("Z", "Z.py", "Z_Section", "Z_section_Abaqus.py", "Z", None),
    ("RHS", "RHS.py", "RHS", "RHS_section_Abaqus.py", "RHS",
     "build_model(model_name=job_name, H=SEC_HEIGHT, B=SEC_WIDTH, L=LENGTH,\n"
     "                material_type=MATERIAL_TYPE, plies=PLIES if MATERIAL_TYPE == 'composite' else None,\n"
     "                bc_type=BC)"),
]
for key, src, oname, out, prefix, call in OLD:
    if call is None:
        call = OLD[0][5]
    s = open(os.path.join(HERE, "orig", src), encoding="utf-8").read().replace("\r\n", "\n")
    assert s.startswith("# -*- coding: utf-8 -*-\n"), src
    i_main = s.index("if __name__ == '__main__':")
    m = list(re.finditer(r"^WORK_DIR\s*=.*$", s, re.M))
    assert len(m) == 1, src
    body = s[:i_main]
    body = body[:m[0].end()] + "\n" + CASE_BLOCK + body[m[0].end():]
    if key == "RHS":
        # bug fix (1 Dec 2026): the SS axial anchor was picked at the middle of the top wall,
        # which is not a vertex of the RHS, so the set AxialAnchor was empty and SS jobs failed
        old_v = "        'vertex_bot': v.findAt(((0.0, hh, 0.0),)),   # a corner-ish node for anchor\n"
        assert body.count(old_v) == 1
        body = body.replace(old_v, "        'vertex_bot': v.findAt(((bh, hh, 0.0),)),    # top-right corner (bug fix: was (0, hh), not a vertex)\n")
    # noGUI runs need the CAE modules (step, load, interaction, job ...); in the GUI they were already loaded
    assert body.count("from abaqusConstants import *\n") == 1, src
    body = body.replace("from abaqusConstants import *\n",
                        "from abaqusConstants import *\nfrom caeModules import *   # needed when run with  abaqus cae noGUI=...\n")
    body = body.rstrip() + "\n\n\n" + READ_EIG + "\n\n\n"
    head = "# -*- coding: utf-8 -*-\n" + HEADER_OLD % (oname, out)
    body = head + body[len("# -*- coding: utf-8 -*-\n"):]
    s_out = body + "if __name__ == '__main__':\n" + main_block(prefix, call)
    for bc in ("SS", "CC", "CS"):
        o = out.replace("_Abaqus.py", "_%s_Abaqus.py" % bc)
        t = s_out.replace("BC        = 'SS'", "BC        = '%s'" % bc, 1).replace("noGUI=" + out, "noGUI=" + o)
        assert ("BC        = '%s'" % bc) in t and ("noGUI=" + o) in t
        open(os.path.join(OUT, o), "w", encoding="utf-8").write(t)

# ---------------------------------------------------------------- new scripts
T = open(os.path.join(HERE, "new_template.py"), encoding="utf-8").read()

NEW = {
    "L": dict(
        out="L_section_Abaqus.py", prefix="L", title="L-SECTION (ANGLE)",
        geometry="L-section (angle, equal wall thickness; GBT code shape 'l'):\n"
                 "  - leg 1: horizontal, length a, from the corner (0, 0) to (a, 0)\n"
                 "  - leg 2: vertical,   length b, from the corner (0, 0) to (0, b)",
        dims="LEG_A       = 20.0    # a [mm], horizontal leg\n"
             "LEG_B       = 50.0    # b [mm], vertical leg\n"
             "TOTAL_THICK = 1.0     # t [mm], wall thickness (isotropic case)",
        plies="PLIES         = %s   # (angle [deg], ply thickness [mm]); 0 deg = along the column (Sym1)" % SYM1,
        walls="    a, b = LEG_A, LEG_B\n"
              "    return [(a, 0.0, 0.0, 0.0, 'leg'), (0.0, 0.0, 0.0, b, 'leg')]\n\n\n"
              "def anchor_vertex():\n"
              "    return (0.0, 0.0)          # corner of the angle\n\n\n"
              "ORIENT_FLAT_WALLS = False      # as in the validated C-section script",
        part_plies="    return list(PLIES)",
        part_thick="    return TOTAL_THICK",
        seed="LEG_B"),
}
HAT_DIMS = ("BASE_A   = 50.0    # a  [mm], overall width of the base plate (of one hat)\n"
            "HEIGHT_B = 100.0   # b  [mm], height of the hat (base mid-line to top mid-line)\n"
            "TOP_A1   = 20.0    # a1 [mm], top width (between the two top corners)\n"
            "INNER_A2 = 30.0    # a2 [mm], inner base (between the two leg feet)\n"
            "T_BASE   = 1.0     # tb [mm], base plate thickness (isotropic case)\n"
            "T_STIFF  = 1.0     # ts [mm], hat stiffener thickness (isotropic case); feet = tb + ts")
HAT_PLIES = ("PLIES_BASE    = %s   # base plate (Sym1)\n"
             "PLIES_STIFF   = %s   # hat stiffener (Sym1)\n"
             "# (angle [deg], ply thickness [mm]); 0 deg = along the column.\n"
             "# Feet = base plies first, then stiffener plies (the stiffener lies on the base)." % (SYM1, SYM1))
HAT_PP = ("    if part == 'foot':\n"
          "        return list(PLIES_BASE) + list(PLIES_STIFF)\n"
          "    if part == 'base':\n"
          "        return list(PLIES_BASE)\n"
          "    return list(PLIES_STIFF)")
HAT_PT = ("    if part == 'foot':\n"
          "        return T_BASE + T_STIFF\n"
          "    if part == 'base':\n"
          "        return T_BASE\n"
          "    return T_STIFF")
NEW["HAT"] = dict(
    out="Single_hat_Abaqus.py", prefix="HAT", title="SINGLE TOP-HAT STIFFENER ON A BASE PLATE",
    geometry="Single top-hat stiffener on a flat base plate (GBT code shape 'hat'):\n"
             "  - base plate: horizontal, width a, centred at x = 0 (Y = 0)\n"
             "  - two legs from the leg feet (+-a2/2, 0) to the top corners (+-a1/2, b)\n"
             "  - top: horizontal, width a1, at Y = b\n"
             "  - feet (base outside the legs, |x| > a2/2) = base + stiffener flange,\n"
             "    one wall with the stacked lay-up (thickness tb + ts); inner base = base only",
    dims=HAT_DIMS, plies=HAT_PLIES,
    walls="    a, b, a1, a2 = BASE_A, HEIGHT_B, TOP_A1, INNER_A2\n"
          "    return [(-a / 2.0, 0.0, -a2 / 2.0, 0.0, 'foot'),\n"
          "            (-a2 / 2.0, 0.0, a2 / 2.0, 0.0, 'base'),\n"
          "            (a2 / 2.0, 0.0, a / 2.0, 0.0, 'foot'),\n"
          "            (-a2 / 2.0, 0.0, -a1 / 2.0, b, 'stiffener'),\n"
          "            (-a1 / 2.0, b, a1 / 2.0, b, 'stiffener'),\n"
          "            (a1 / 2.0, b, a2 / 2.0, 0.0, 'stiffener')]\n\n\n"
          "def anchor_vertex():\n"
          "    return (-INNER_A2 / 2.0, 0.0)   # left leg foot\n\n\n"
          "ORIENT_FLAT_WALLS = True        # base walls: normal towards the stiffener (+Y)",
    part_plies=HAT_PP, part_thick=HAT_PT, seed="HEIGHT_B")
NEW["DHAT"] = dict(
    out="Double_hat_Abaqus.py", prefix="DHAT", title="DOUBLE TOP-HAT STIFFENER ON A BASE PLATE",
    geometry="Double top-hat: two identical hats side by side on one base plate (GBT code\n"
             "shape 'dhat'):\n"
             "  - base plate: horizontal, width 2a, from x = -a to x = +a (Y = 0)\n"
             "  - hat centres at x = -a/2 and x = +a/2; each hat: legs from (cx +- a2/2, 0)\n"
             "    to (cx +- a1/2, b), top width a1 at Y = b\n"
             "  - feet (base outside the legs of each hat) = base + stiffener flange, one wall\n"
             "    with the stacked lay-up (tb + ts); the two middle feet meet at x = 0 and are\n"
             "    one wall here; inner bases = base only",
    dims=HAT_DIMS.replace("(of one hat)", "(of ONE hat; total base = 2a)"), plies=HAT_PLIES,
    walls="    a, b, a1, a2 = BASE_A, HEIGHT_B, TOP_A1, INNER_A2\n"
          "    w = []\n"
          "    for cx in (-a / 2.0, a / 2.0):\n"
          "        w += [(cx - a2 / 2.0, 0.0, cx + a2 / 2.0, 0.0, 'base'),\n"
          "              (cx - a2 / 2.0, 0.0, cx - a1 / 2.0, b, 'stiffener'),\n"
          "              (cx - a1 / 2.0, b, cx + a1 / 2.0, b, 'stiffener'),\n"
          "              (cx + a1 / 2.0, b, cx + a2 / 2.0, 0.0, 'stiffener')]\n"
          "    w += [(-a, 0.0, -a / 2.0 - a2 / 2.0, 0.0, 'foot'),               # outer left foot\n"
          "          (-a / 2.0 + a2 / 2.0, 0.0, a / 2.0 - a2 / 2.0, 0.0, 'foot'),  # middle feet (one wall)\n"
          "          (a / 2.0 + a2 / 2.0, 0.0, a, 0.0, 'foot')]                   # outer right foot\n"
          "    return w\n\n\n"
          "def anchor_vertex():\n"
          "    return (-BASE_A / 2.0 - INNER_A2 / 2.0, 0.0)   # left leg foot of the left hat\n\n\n"
          "ORIENT_FLAT_WALLS = True        # base walls: normal towards the stiffeners (+Y)",
    part_plies=HAT_PP, part_thick=HAT_PT, seed="HEIGHT_B")

for key, d in NEW.items():
    s = T
    for k, v in (("@@TITLE@@", d["title"]), ("@@GEOMETRY_TEXT@@", d["geometry"]),
                 ("@@DIMENSIONS@@", d["dims"]), ("@@PLIES@@", d["plies"]),
                 ("@@WALLS@@", d["walls"]), ("@@PART_PLIES@@", d["part_plies"]),
                 ("@@PART_THICK@@", d["part_thick"]), ("@@SEED_REF@@", d["seed"]),
                 ("@@READ_EIG@@", READ_EIG),
                 ("@@MAIN@@", main_block(d["prefix"],
                   "build_model(model_name=job_name, L=LENGTH, material_type=MATERIAL_TYPE, bc_type=BC)").rstrip("\n"))):
        assert k in s, (key, k)
        s = s.replace(k, v)
    assert "@@" not in s, key
    for bc in ("SS", "CC", "CS"):
        o = d["out"].replace("_Abaqus.py", "_%s_Abaqus.py" % bc)
        t = s.replace("BC            = 'SS'", "BC            = '%s'" % bc, 1)
        t = t.replace('in ABAQUS (2017 or newer), one case per run.', 'in ABAQUS (2017 or newer), one case per run.\nRUN:  abaqus cae noGUI=%s' % o, 1)
        assert ("BC            = '%s'" % bc) in t and ("noGUI=" + o) in t
        open(os.path.join(OUT, o), "w", encoding="utf-8").write(t)
print(sorted(os.listdir(OUT)))
