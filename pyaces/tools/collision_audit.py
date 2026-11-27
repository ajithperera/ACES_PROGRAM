#!/usr/bin/env python3
"""Check how aces2py.so resolves the routines aces2 defines more than once.

aces2 is ~150 module libraries that were never meant to share a link unit:
the same routine name is defined in several of them, with different code
behind it. The classic build is fine because each executable links only its
own ACES_LINK_LISTS entry, in order. build.sh reproduces that for every module
pyaces enters (tools/partial.txt): `ld -r` over the module's list, then every
code symbol except the entry points made local (tools/partial_link.py). What
remains global is the entry points, the COMMON blocks, and the few libraries
linked once for everybody (LIST_DEF_LIBS, the MPI stubs, lb and linpack).

  python3 tools/collision_audit.py            # report against the baseline
  python3 tools/collision_audit.py --update   # accept the current state
  python3 tools/collision_audit.py --calls    # fail if a call binds to data

It reports three things:

  calls      A call from a pyaces object or a partial object (a U symbol in
             it) that the .so defines as data. That happens when a COMMON
             block has the routine's name (`common /abcd/` and SUBROUTINE
             ABCD are both abcd_): the call jumps into BSS and faults on
             instruction fetch. No reading of this is correct, so --calls
             fails the build. (Runhbar once called lambda's COMMON /HBAR/.)

  shadow     The same inside a partial object: a COMMON block there has the
             name of a routine some library of that module's list defines
             and calls. `ld -r` binds it as the classic link would, to the
             data, so xMODULE carries the same latent fault; it is reported,
             not fixed.

  dup        A routine defined by more than one of the libraries the final
             link shares (LIST_DEF_LIBS and the rest, see build.sh) and pulled
             into the .so. The one the link took serves every caller outside
             the partial objects. "same" means the two sources match once
             comments are dropped.

Before 2026-11 (T-01) the .so linked all ~107 archives in one group, this
script counted where a caller got a different routine than in its classic
executable (296 in the 2026-10 baseline), and ~60 renames in
tools/localize.txt held the link together.
"""
import argparse, collections, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ACES2 = os.path.normpath(os.path.join(HERE, '..', '..', 'aces2'))
SO_GLOB = os.path.normpath(os.path.join(HERE, '..', 'Main', 'build'))
BASELINE = os.path.join(HERE, 'collision_baseline.txt')
PARTIAL = os.path.join(HERE, 'partial.txt')
# The libraries build.sh's final link shares, in its order.
GLOBAL = ['libr', 'libr_extn', 'acesutil', 'acescore', 'tools', 'mpw', 'mpistubs',
          'lb', 'linpack']

sys.path.insert(0, HERE)
from partial_link import link_list  # noqa: E402


def find_so():
    for f in sorted(os.listdir(SO_GLOB)):
        if f.startswith('aces2py') and f.endswith('.so'):
            return os.path.join(SO_GLOB, f)
    sys.exit(f'no aces2py*.so under {SO_GLOB} -- build pyaces first')


def nm(path, *flags):
    return subprocess.run(['nm', *flags, path], capture_output=True, text=True).stdout


def lib(name):
    return f'{ACES2}/lib/lib{name}.a'


def partial_modules():
    out = {}
    for line in open(PARTIAL):
        line = line.split('#')[0].split()
        if line:
            out[line[0]] = line[1].split(',')
    return out


def source_of(mod, sym):
    name = sym.rstrip('_')
    d = f'{ACES2}/{mod}'
    if not os.path.isdir(d):
        return None
    for ext in ('.F', '.f'):
        p = f'{d}/{name}{ext}'
        if os.path.isfile(p):
            return p
    hit = subprocess.run(
        ['grep', '-rlniE', rf'^ +(subroutine|.*function) +{name} *\(', d],
        capture_output=True, text=True).stdout.split('\n')
    for p in hit:
        if p.endswith(('.F', '.f')):
            return p
    return None


def code_of(path):
    if not path:
        return None
    return [l.rstrip().lower() for l in open(path, errors='ignore').read().split('\n')
            if l[:1] not in ('c', 'C', '*', '!') and l.strip()]


def calls_into_data(so):
    """U symbols of the pyaces and partial objects that the .so defines as data.

    Fortran objects reference commons as C, never U, so every U in them is a
    call. The two C objects (the f2py module and fortranobject) are left out:
    they legitimately reference C data such as PyFortran_Type.
    """
    data = set()
    for line in nm(so, '--defined-only').split('\n'):
        p = line.split()
        if len(p) == 3 and p[1] in ('B', 'b', 'D', 'd'):
            data.add(p[2])
    out = []
    for f in sorted(os.listdir(SO_GLOB)):
        if not f.endswith('.o') or f in ('aces2pymodule.o', 'fortranobject.o'):
            continue
        for line in nm(os.path.join(SO_GLOB, f), '--undefined-only').split('\n'):
            p = line.split()
            if len(p) == 2 and p[0] == 'U' and p[1] in data:
                out.append(f'{p[1]} {f}')
    return out


def shadows():
    """COMMON blocks in a partial object named like a routine its list calls."""
    out = []
    for mod in partial_modules():
        part = os.path.join(SO_GLOB, f'part_{mod}.o')
        data = {p[2] for p in (l.split() for l in nm(part, '--defined-only').split('\n'))
                if len(p) == 3 and p[1] in 'BCD'}
        text, called = collections.defaultdict(set), set()
        for name in link_list(ACES2, mod):
            if not os.path.isfile(lib(name)):
                continue
            for line in nm(lib(name)).split('\n'):
                p = line.split()
                if len(p) == 3 and p[1] == 'T':
                    text[p[2]].add(name)
                elif len(p) == 2 and p[0] == 'U':
                    called.add(p[1])
        for sym in sorted(data & set(text) & called):
            out.append(f'shadow {sym} {mod} {",".join(sorted(text[sym]))}')
    return out


def duplicates():
    """Routines more than one shared library defines, and which one the link took."""
    defs = collections.defaultdict(dict)          # sym -> {lib: member}
    for name in GLOBAL:
        for line in nm(lib(name), '-A', '--defined-only').split('\n'):
            m = re.match(r'[^:]+:([^:]+):\S+ T (\S+)$', line)
            if m:
                defs[m.group(2)].setdefault(name, m.group(1))
    included = set()
    mapfile = os.path.join(SO_GLOB, 'aces2py.map')
    text = open(mapfile).read().split('\nAllocating common symbols')[0]
    for m in re.finditer(r'/lib([^/()]+)\.a\(([^)]+)\)', text):
        included.add((m.group(1), m.group(2)))
    out = []
    for sym, where in sorted(defs.items()):
        if len(where) < 2:
            continue
        won = [n for n in GLOBAL if n in where and (n, where[n]) in included]
        if not won:
            continue
        others = [n for n in where if n != won[0]]
        same = all(code_of(source_of(won[0], sym)) is not None and
                   code_of(source_of(won[0], sym)) == code_of(source_of(n, sym))
                   for n in others)
        out.append(f'dup {sym} {won[0]} {",".join(others)} {"same" if same else "differs"}')
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--update', action='store_true',
                    help='rewrite the baseline with the current findings')
    ap.add_argument('--calls', action='store_true',
                    help='only check that pyaces and partial objects call code, '
                         'not data; exit 1 if any call binds to a COMMON block')
    args = ap.parse_args()
    so = find_so()

    if args.calls:
        bad = calls_into_data(so)
        print(f'@COLLISION_AUDIT: {len(bad)} calls from pyaces or partial objects '
              f'bound to data instead of code')
        for l in bad:
            sym, obj = l.split()
            print(f'    {sym:22s} called from {obj}, defined as data in the .so')
        return 1 if bad else 0

    current = shadows() + duplicates()
    if args.update:
        with open(BASELINE, 'w') as fh:
            fh.write('# shadow  symbol  module  libraries-defining-the-routine\n'
                     '# dup     symbol  library-the-link-took  other-libraries  same|differs\n')
            fh.write('\n'.join(current) + '\n')
        print(f'baseline updated: {len(current)} entries')
        return 0

    known = set()
    if os.path.isfile(BASELINE):
        known = {l.strip() for l in open(BASELINE) if l.strip() and not l.startswith('#')}
    kinds = collections.Counter(l.split()[0] for l in current)
    print(f'@COLLISION_AUDIT: {len(current)} findings ({len(known)} in the baseline): '
          f'{kinds["shadow"]} COMMON shadows in partial objects, '
          f'{kinds["dup"]} routines several shared libraries define '
          f'({sum(1 for l in current if l.endswith(" differs"))} with different code)')
    for l in sorted(known - set(current)):
        print(f'  gone since the baseline: {l}')
    new = [l for l in current if l not in known]
    if new:
        print()
        print('@COLLISION_AUDIT: NEW findings -- check them, then accept them with '
              'tools/collision_audit.py --update')
        for l in new:
            print(f'    {l}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
