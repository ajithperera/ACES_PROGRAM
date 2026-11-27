#!/usr/bin/env python3
"""Partially link one aces2 module the way its classic executable is linked (T-01).

    python3 tools/partial_link.py MODULE ENTRY[,ENTRY...] ACES_DIR OUT.o

The classic build links xMODULE as
    $(LD) -o xMODULE <main object> -l<lib1> -l<lib2> ... <numerical/MPI libs>
where the -l list is MODULE's entry in ACES_LINK_LISTS (aces2/Makefiles/
GNUmakefile; ${LIST_DEF_LIBS} expanded, "<MODULE>mods" appended), each archive
scanned once, in order. This does the same with `ld -r`, starting from the
entry routines (-u ENTRY) instead of the main program, over the archives of
that list. Every
reference the list resolves is bound inside OUT.o exactly as in xMODULE.

Then every defined text symbol except ENTRY... is made local, so nothing in OUT.o can win or lose a name in the
shared library link. Data symbols (COMMON blocks, initialized COMMON) stay
global: modules called one after another in the same process share their
state through them. Those this object defines outright (BLOCK DATA, or a
block an object allocates) are made weak, so they merge with the archives'
copy instead of being defined twice.
"""

import os
import re
import subprocess
import sys
import tempfile

# Libraries left out of every partial link, so that each module calls the one
# copy the .so links. acescore keeps state in SAVEd locals as well as COMMON
# blocks (aces_init remembers that memory is already allocated): with a copy
# per module, the second module to start re-initialized, and V2JA found no
# memory ("@V2JA: Insufficient memory available"). Its routines are defined
# nowhere else that these lists reach, so the classic binding is unchanged.
SHARED = {'acescore'}


def link_list(aces, module):
    mk = open(os.path.join(aces, 'Makefiles', 'GNUmakefile')).read()
    mk = mk.replace('\\\n', ' ')
    defs = re.search(r'^LIST_DEF_LIBS\s*\?=\s*(\S+)', mk, re.M).group(1)
    lists = re.search(r'^ACES_LINK_LISTS\s*=\s*(.*)$', mk, re.M).group(1).split()
    for entry in lists:
        parts = entry.replace('${LIST_DEF_LIBS}', defs).split(':')
        if parts[0] == module:
            return parts + [module + 'mods']
    return [module] + defs.split(':') + [module + 'mods']


def main():
    module, entries, aces, out = sys.argv[1], sys.argv[2].split(','), sys.argv[3], sys.argv[4]
    libdir = os.path.join(aces, 'lib')
    archives = [os.path.join(libdir, f'lib{l}.a') for l in link_list(aces, module)]
    archives = [a for a in archives if os.path.isfile(a)
                and os.path.basename(a)[3:-2] not in SHARED]
    with tempfile.TemporaryDirectory() as tmp:
        undef = [a for e in entries for a in ('-u', e)]
        r_cmd = ['ld', '-r', '-o', out] + undef + archives
        r = subprocess.run(r_cmd, capture_output=True, text=True)
        noise = re.compile(r'alignment \d+ of normal symbol|alignment discrepancies')
        for line in r.stderr.splitlines():
            if not noise.search(line):
                print(line, file=sys.stderr)
        if r.returncode:
            sys.exit(f'ld -r failed for {module}')
        syms = subprocess.run(['nm', '--defined-only', out], capture_output=True, text=True).stdout
        keep = set(entries)
        weak = []
        for line in syms.splitlines():
            f = line.split()
            if len(f) == 3 and f[1] in 'BDCGSRV':     # global data: COMMON and friends
                keep.add(f[2])
                if f[1] != 'C':
                    weak.append(f[2])
        missing = [e for e in entries if not re.search(rf' T {re.escape(e)}$', syms, re.M)]
        if missing:
            sys.exit(f'{module}: {out} defines no T {missing}')
        keepf = os.path.join(tmp, 'keep')
        with open(keepf, 'w') as f:
            f.write('\n'.join(sorted(keep)) + '\n')
        # A COMMON block that some member initializes (BLOCK DATA) or allocates
        # itself is a real definition here and again in the archives the .so
        # links. Weak here, so the two merge into one block in the .so.
        weakf = os.path.join(tmp, 'weak')
        with open(weakf, 'w') as f:
            f.write('\n'.join(sorted(weak)) + '\n')
        subprocess.run(['objcopy', f'--keep-global-symbols={keepf}',
                        f'--weaken-symbols={weakf}', out], check=True)
    print(f'partial link {module}: {len(archives)} archives '
          f'({" ".join(os.path.basename(a)[3:-2] for a in archives)}), exports {",".join(entries)}')


if __name__ == '__main__':
    main()
