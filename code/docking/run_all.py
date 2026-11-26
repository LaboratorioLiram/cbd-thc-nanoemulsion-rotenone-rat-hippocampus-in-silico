# -*- coding: utf-8 -*-
"""Runs the whole pipeline for the study described in study_config.py.

   Usage:
     python run_all.py                 run everything
     python run_all.py --until 06    stop after the redocking validation
     python run_all.py --from 06     resume from the validation step
     python run_all.py --check       only check the configuration and exit

   Each step skips what is already done, so it can be interrupted and resumed.
"""
import os, sys, time, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = HERE
sys.path.insert(0, SCRIPTS)

STEPS = [
    ("02", "02_receptors.py",    "download PDBs and split receptor / reference ligand"),
    ("03", "03_prep_pdbqt.py",   "protonate at pH 7.4 and write PDBQT"),
    ("04", "04_ligands.py",      "prepare the compounds and the reference ligands"),
    ("05", "05_dock.py",         "DOCKING (long step: ~1 min per run)"),
    ("06", "06_validate.py",     "redocking validation (criterion: RMSD <= 2.0 A)"),
    ("14", "14_site_occupancy.py", "orthosteric site occupancy"),
    ("07", "07_interactions.py", "interaction profile with PLIP"),
    ("08a", "08a_render_poses.py", "render the poses in PyMOL"),
    ("08b", "08b_figures.py",    "assemble the figures"),
    ("09", "09_tables.py",       "tables (.docx)"),
    ("10", "10_conservation.py", "pocket conservation across orthologues"),
]


def main():
    args = sys.argv[1:]
    if "--check" in args:
        import targets
        sys.exit(1 if targets.check_config() else 0)

    start = args[args.index("--from") + 1] if "--from" in args else None
    until = args[args.index("--until") + 1] if "--until" in args else None

    import targets
    print("=" * 72)
    print("study:", targets.STUDY["name"], "|", targets.STUDY["compound"],
          "|", targets.STUDY["species"])
    print("output:", targets.ROOT)
    print("targets:", len(targets.TARGETS))
    print("=" * 72)
    if targets.check_config():
        print("Fix the configuration before continuing.")
        sys.exit(1)
    print()

    enabled = start is None
    for num, script, desc in STEPS:
        if start and num == start:
            enabled = True
        if not enabled:
            continue
        print("-" * 72)
        print("[%s] %s" % (num, desc))
        print("-" * 72, flush=True)
        t0 = time.time()
        r = subprocess.run([sys.executable, os.path.join(SCRIPTS, script)],
                           cwd=HERE, env={**os.environ, "PYTHONIOENCODING": "utf-8"})
        if r.returncode != 0:
            print("\n[%s] FAILED (code %d). Pipeline stopped." % (num, r.returncode))
            sys.exit(r.returncode)
        print("[%s] finished in %.1f s\n" % (num, time.time() - t0), flush=True)
        if until and num == until:
            break

    print("=" * 72)
    print("DONE. Results in:", targets.ROOT)
    print("  figures/   figures as 300 dpi TIFF")
    print("  tables/    tables (.docx)")
    print("  results/   CSV files for the supplementary material")
    print("=" * 72)


if __name__ == "__main__":
    main()
