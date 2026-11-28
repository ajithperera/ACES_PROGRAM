#!/usr/bin/env python3
"""Classify the ACES II fast test suite (ACES_PROGRAM/aces2/tests/fast) for
pyaces compatibility. pyaces exposes Runints, Runscf, Runcc, Runhbar, Runpccd,
Runprops, Runee, Rundirmp2, Runintgrt and Rungrads. Geometry optimizations with
analytic gradients run as Optimize (category OPT, T-28): pyaces_run_case.py
runs one Init()+Rungrads cycle per process until Joda reports convergence.
Numerical gradients, frequencies (VIB) and the gradient routes Rungrads does
not run are excluded.

A case with a SCRIPT instead of a ZMAT chains several jobs in a shell script.
It is CHAIN (T-29) when the script runs no ACES II program but xaces2 and every
ZMAT it writes is one of the categories above: the suite runner then runs the
script itself, with script_bin/xaces2, which runs each job through pyaces,
first on PATH. Any other script stays SCRIPT, with the reason.

  python3 classify_suite.py           # rewrite suite_classification.tsv
  python3 classify_suite.py --check   # exit 1 if the TSV differs from the rules

Every routing decision belongs in classify(), never only in the TSV: an edit
made by hand there is lost the next time this script runs.
"""
import ast
import os
import re
import sys

SUITE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "aces2", "tests", "fast")
CASES = os.path.join(SUITE, "cases")
TEST_RESULTS = os.path.join(SUITE, "test_results")
RUN_TESTS = os.path.join(SUITE, "run_tests.py")

# CALC= values that route through Runcc (xvcc handles all of these in the
# traditional pipeline: MP2 is a VCC-internal special case too).
CC_METHODS = {
    "SCF", "HF", "MBPT(2)", "MP2", "MBPT(3)", "MP3", "MBPT(4)", "MP4",
    "SDQ-MBPT(4)", "CCD", "QCISD", "CCSD", "CCSD(T)", "CCSD+T(CCSD)",
    "CCSD(T)_L", "CC2", "CC3", "CCSDT-1", "CCSDT-1B", "CCSDT-2", "CCSDT-3",
    "CCSDT", "CI(SD)", "CISD", "QCISD(T)", "UCC(4)", "LCCD", "LCCSD",
    "CCD+ST(CCD)", "BD", "BD(T)", "CCSDTQ", "CCSDT-4",
}
PCCD_METHODS = {"PCCD", "PCCD(T)"}
# Categories the suite runner runs, one pyaces_run_case.py entry point each.
RUNNABLE = ("SCF", "CC", "EOM", "PCCD", "KS", "OPT")
EOM_MARKERS = {"EOM", "EOM-CCSD", "EOM-CCSD(T)", "EOMCC", "EOMEE", "EOMIP", "EOMEA"}


def parse_test_results(path):
    entries = {}
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f]
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        # "<name> zmat.<name>", or the bare "<name>" the newer entries use
        # (aces2/tests/fast/run_tests.py reads only the first field too)
        fields = lines[i].split()
        name, src = fields[0], " ".join(fields[1:])
        # "<RECORD> N": N=1 checks the record's first element, N>1 its N-th
        # element, carried as "RECORD#N" (as aces2's run_tests.py does)
        record_line = lines[i + 1].split()
        record = record_line[0]
        if len(record_line) > 1 and int(record_line[1]) > 1:
            record = f"{record}#{int(record_line[1])}"
        value = lines[i + 2].strip()
        entries[name] = {"src": src, "record": record, "value": value}
        i += 3
    return entries


def tolerance_overrides(path=RUN_TESTS):
    """aces2's per-case TOLERANCE_OVERRIDES, read from run_tests.py without
    running it. The suite runner takes these; every other case keeps its
    default tolerance (an empty TSV field)."""
    with open(path) as f:
        tree = ast.parse(f.read(), path)
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and getattr(node.targets[0], "id", None) == "TOLERANCE_OVERRIDES"):
            return ast.literal_eval(node.value)
    return {}


def parse_zmat_keywords(zmat_path):
    """Return dict of ACES2 keyword=value pairs (uppercased keys), collapsed
    across the (possibly multi-line, comma-separated) *ACES2(...) block or the
    older bare '*ACES2' + following KEY=VAL lines form."""
    with open(zmat_path, errors="replace") as f:
        text = f.read()
    kw = {}
    start = text.find("*ACES2(")
    if start != -1:
        # Balanced-paren scan -- values like CALC=CCSD(T) contain their own
        # parens, so a non-greedy regex to the first ")" truncates the block.
        depth = 0
        i = start + len("*ACES2")
        body_start = i + 1
        body_end = None
        for j in range(i, len(text)):
            if text[j] == "(":
                depth += 1
            elif text[j] == ")":
                depth -= 1
                if depth == 0:
                    body_end = j
                    break
        body = text[body_start:body_end] if body_end else ""
    else:
        m2 = re.search(r"\*ACES2\s*\n(.*?)\n\s*\n", text, re.S)
        body = m2.group(1) if m2 else ""
    for tok in re.split(r"[,\n]", body):
        tok = tok.strip()
        if not tok or "=" not in tok:
            continue
        k, v = tok.split("=", 1)
        kw[k.strip().upper()] = v.strip().upper()

    # ACES II's classic convention: a '*' suffix on a Z-matrix variable name
    # (e.g. "H 1 R* 2 A*") marks it for optimization -- independent of, and
    # much more common in this archive than, an explicit GEOM_OPT/VIB
    # keyword. Only look at the geometry section (before *ACES2), and strip
    # comments first so a stray '#... *foo' note can't false-positive.
    geom_section = text.split("*ACES2", 1)[0]
    geom_section = "\n".join(l.split("#", 1)[0] for l in geom_section.splitlines())
    starred = bool(re.search(r"\b\w+\*", geom_section))

    return kw, starred


def opt_unsupported(kw, calc, excite, estate):
    """Why Rungrads cannot run this optimization's gradients, or None. The
    same routes Rungrads itself stops on (a2_pyf/rungrads.F)."""
    if kw.get("GRAD_CALC", "") == "NUMERICAL":
        return "GRAD_CALC=NUMERICAL (opt_numrcl.F: energies at displaced geometries)"
    if calc == "ACCSD(T)":
        return "ACCSD(T) gradients need xlcct after xlambda"
    if excite not in ("", "NONE") or estate not in ("", "OFF") or any(
            m in calc for m in EOM_MARKERS):
        return "EOM gradients (xvee and the EOM densities)"
    if kw.get("INIT_HESSIAN", "") == "EXACT" or "EVAL_HESS" in kw:
        return "a Hessian during the optimization (xvdint, xcphf)"
    if kw.get("INTEGRALS", "") == "ERD":
        return "INTEGRALS=ERD (xerdints, xerdgrad)"
    # "direct" is often a bare word ("fock=ao,direct,integrals=gamess"), which
    # parse_zmat_keywords drops; FOCK=AO and INTEGRALS=GAMESS go with it.
    if (kw.get("INTEGRALS", "") == "GAMESS" or kw.get("FOCK", "") == "AO"
            or kw.get("DIRECT", "") == "ON"):
        return "direct integrals (no xvmol; GAMESS gradients with xscfgrd)"
    if "DROPMO" in kw:
        return "frozen-core gradients (DROPMO: runchg and a second xvtran/xintprc)"
    if kw.get("SCF_TYPE", "") == "KS" or "DFT" in kw.get("SCF_TYPE", ""):
        return "DFT gradients (xintgrt, xvksdint)"
    if "FNO_KEEP" in kw:
        return "FNO"
    return None


def classify(name, kw, starred):
    calc = kw.get("CALC", "SCF")
    ref = kw.get("REFERENCE", kw.get("REF", "RHF"))
    geom = kw.get("GEOM_OPT", kw.get("GEOM", ""))
    vib = kw.get("VIB", "")
    excite = kw.get("EXCITE", "")
    estate = kw.get("ESTATE_PROP", "")
    deriv_lvl = kw.get("DERIV_LEV", "")

    # A geometry optimization: starred Z-matrix variables (ACES II's implicit
    # GEOM_OPT) or a GEOM_OPT keyword. These run as Optimize (T-28) unless a
    # rule below or in opt_unsupported() excludes them.
    opt = starred or geom not in ("", "NOOPTIMIZE", "OFF")

    reasons = []
    if vib not in ("", "OFF", "NO"):
        reasons.append(f"VIB={vib} (Hessian/gradient path)")
        if starred:
            reasons.append("starred Z-matrix variable(s) (implicit GEOM_OPT)")
    if deriv_lvl not in ("", "0") and not (opt and deriv_lvl == "1"):
        reasons.append(f"DERIV_LEV={deriv_lvl}")
    if any(m in calc for m in ("MRCC",)):
        reasons.append("MRCC (already dropped from suite as unsupportable)")
    # The next three were hand-edited into the TSV (e9e0a31b, 67cfb87d) before
    # they lived here; regenerating the TSV used to silently undo them. Each is
    # a driver loop or extra program that one pyaces entry point cannot replay.
    if calc == "CCSD(TQ)":
        reasons.append("CCSD(TQ): post_scf_eneg.F runs xvcc5t then xvcc5q after "
                       "xvcc; pyaces has no entry point for either")
    if kw.get("BRUECKNER", "OFF") not in ("OFF", "NO"):
        reasons.append("Brueckner: the driver repeats vscf/vtran/intprc/vcc "
                       "until the orbitals settle")
    if kw.get("HFSTABILITY", "") == "FOLLOW":
        reasons.append("HFSTABILITY=FOLLOW: precc.F re-runs vtran/intprc off the "
                       "SCFKICK record after the SCF is rotated")
    if kw.get("SCF_TYPE", "").startswith("OEP"):
        reasons.append("SCF_TYPE=OEP*: scf_eneg.F runs xintpack and xintpack2vmol "
                       "before xvscf; pyaces has no entry point for either")
    # PROPS=EOM_NLO, NMR, J_FC, ...: init.F's Higher_order_props, response
    # passes after the energy that no pyaces entry point runs.
    props = kw.get("PROPS", "")
    if props not in ("", "OFF", "NONE", "0", "FIRST_ORDER", "1"):
        reasons.append(f"PROPS={props}: higher-order properties after the "
                       "energy, which no pyaces entry point computes")
    if kw.get("PROGRAM", "") == "PCCD":
        reasons.append("PROGRAM=PCCD: aces2/main.F hands the job to xrunpccd, which "
                       "runs xjoda again and the OO-pCCD loop; Runpccd does not")

    # QRHF (without MAKERHF) makes joda/gtflgs.F internally force the
    # reference to UHF/ROHF regardless of any explicit REFERENCE=/REF=
    # keyword (see gtflgs.F's own "Ajith 03/2000" comment) -- Runscf/Runcc
    # must be called with iuhf=1 for these cases even though the ZMAT
    # itself never says REFERENCE=UHF. MAKERHF (rare, "dangerous keyword",
    # unused anywhere in this suite) is the only thing that keeps it RHF.
    is_qrhf = any(k.startswith("QRHF_G") for k in kw) and "MAKERHF" not in kw
    iuhf = 0 if (ref == "RHF" and not is_qrhf) else 1

    if reasons:
        return "EXCLUDED", "; ".join(reasons), None, iuhf

    if opt:
        why = opt_unsupported(kw, calc, excite, estate)
        if why:
            return "EXCLUDED", f"optimization: {why}", None, iuhf
        what = "starred variables" if starred else f"GEOM_OPT={geom}"
        return ("OPT", f"{what}, CALC={calc}: Init()+Rungrads per cycle until "
                "Joda sets JODADONE", "Optimize", iuhf)

    if excite not in ("", "NONE") or estate not in ("", "OFF") or any(
        m in calc for m in EOM_MARKERS
    ):
        return "EOM", f"CALC={calc} EXCITE={excite} ESTATE_PROP={estate}", "Runee", iuhf

    if calc in PCCD_METHODS:
        return "PCCD", f"CALC={calc}", "Runpccd", iuhf

    # KS runs vscf and then intgrt for the XC energy (2fa4573b); Runscf alone
    # would report the wrong total energy.
    if kw.get("SCF_TYPE", "") == "KS":
        return ("KS", "KS via Runintgrt: SCF then intgrt_run, same order as the "
                "classic driver", "Runintgrt", iuhf)

    if calc in ("SCF", "HF"):
        return "SCF", f"CALC={calc}", "Runscf", iuhf

    # FOCK=AO MBPT(2) is the direct (AO-driven) MP2 that the classic driver
    # hands to xdirmp2, not xvcc (f68f9692).
    if calc == "MBPT(2)" and kw.get("FOCK", "") == "AO":
        return "CC", f"CALC={calc} direct (fock=ao,direct)", "Rundirmp2", iuhf

    # Default: any other correlated single-point method (CCSD variants, CI
    # variants, MBPT/MPn, ACCSD(T), CCSDTQ, BCCD, QCISD, ...) routes through
    # Vcc in the traditional pipeline too -- treat as CC unless known
    # otherwise, rather than maintaining an exhaustive whitelist.
    return "CC", f"CALC={calc}", "Runcc", iuhf


HEREDOC_RE = re.compile(r"^cat <<\. *>(\S+)\n(.*?)\n\.\n", re.S | re.M)


def parse_zmat_text(text):
    """parse_zmat_keywords for a ZMAT given as text."""
    import tempfile
    with tempfile.NamedTemporaryFile("w", suffix=".zmat") as f:
        f.write(text + "\n")
        f.flush()
        return parse_zmat_keywords(f.name)


def classify_script(name, script_path):
    """CHAIN or SCRIPT for a SCRIPT case (see the module docstring)."""
    with open(script_path, errors="replace") as f:
        text = f.read()
    zmats = [body for target, body in HEREDOC_RE.findall(text) if target == "ZMAT"]
    code = "\n".join(l.split("#", 1)[0] for l in HEREDOC_RE.sub("", text).splitlines())
    programs = sorted(set(re.findall(r"\b(x[a-z][a-z0-9_]*)\b", code)) - {"xaces2"})
    if programs:
        return "SCRIPT", f"runs {', '.join(programs)} itself, not only xaces2", None
    sourced = re.findall(r"^\s*\.\s+.*?([\w.-]+)[\"']?\s*$", code, re.M)
    if sourced:
        return "SCRIPT", f"sources {sourced[0]}, which runs more than xaces2", None
    if not zmats or not re.search(r"\bxaces2\b", code):
        return "SCRIPT", "no xaces2 job with a ZMAT written by the script", None
    jobs = []
    for k, body in enumerate(zmats, 1):
        cat, reason, entrypoint, _ = classify(name, *parse_zmat_text(body))
        if cat not in RUNNABLE:
            return "SCRIPT", f"job {k} of {len(zmats)}: {reason}", None
        jobs.append(entrypoint)
    return ("CHAIN", f"{len(zmats)} xaces2 job(s) ({', '.join(jobs)}), each through "
            "script_bin/xaces2", "Script")


def main():
    entries = parse_test_results(TEST_RESULTS)
    tols = tolerance_overrides()
    rows = []
    for name, info in sorted(entries.items()):
        case_dir = os.path.join(CASES, name)
        zmat_path = os.path.join(case_dir, "ZMAT")
        if not os.path.isfile(zmat_path):
            cat, reason, entrypoint = classify_script(
                name, os.path.join(case_dir, "SCRIPT"))
            rows.append((name, cat, reason, entrypoint, None, info["record"], info["value"],
                         tols.get(name)))
            continue
        kw, starred = parse_zmat_keywords(zmat_path)
        cat, reason, entrypoint, iuhf = classify(name, kw, starred)
        rows.append((name, cat, reason, entrypoint, iuhf, info["record"], info["value"],
                     tols.get(name)))

    counts = {}
    for r in rows:
        counts[r[1]] = counts.get(r[1], 0) + 1

    print("=== Category counts ===")
    for k, v in sorted(counts.items(), key=lambda x: -x[1]):
        print(f"  {k}: {v}")
    print()

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "suite_classification.tsv")
    text = "name\tcategory\treason\tentrypoint\tiuhf\trecord\tref_value\ttolerance\n" + "".join(
        "\t".join("" if x is None else str(x) for x in r) + "\n" for r in rows)
    # --check: report whether the committed TSV is what this script produces,
    # without touching it. Any difference means a rule here and the TSV the
    # suite runner reads have drifted apart.
    if "--check" in sys.argv[1:]:
        with open(out_path) as f:
            current = f.read()
        if current == text:
            print(f"{out_path} matches the classifier ({len(rows)} rows)")
            return 0
        old = {l.split("\t", 1)[0]: l for l in current.splitlines()[1:]}
        new = {l.split("\t", 1)[0]: l for l in text.splitlines()[1:]}
        for name in sorted(set(old) | set(new)):
            if old.get(name) != new.get(name):
                print(f"  - {old.get(name)}\n  + {new.get(name)}")
        print(f"{out_path} differs from the classifier")
        return 1
    with open(out_path, "w") as f:
        f.write(text)
    print(f"Wrote {len(rows)} rows to {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
