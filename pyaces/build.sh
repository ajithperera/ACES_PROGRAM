#!/bin/bash
set -e

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# Toolchain, first match wins:
#  1. PYACES_MODULES, when set (the CMake superbuild; ../build.sh passes the
#     set ../configure recorded). "" uses the current environment (ifx,
#     MKLROOT, python3 with numpy already set up).
#  2. ACES_PROGRAM_MODULES from the environment, when non-empty.
#  3. Run on its own: ../build_config.sh's loader, i.e. ../configure's choice
#     of modules, a setvars script or PATH, and its Fortran and C compilers.
#  4. No build_config.sh: the HiPerGator module set.
source "$SCRIPT_DIR/../cmake/env.sh"
if [ -n "${PYACES_MODULES+set}" ]; then
    aces_load_modules "$PYACES_MODULES"
elif [ -n "${ACES_PROGRAM_MODULES:-}" ]; then
    aces_load_modules "$ACES_PROGRAM_MODULES"
elif [ -f "$SCRIPT_DIR/../build_config.sh" ]; then
    # shellcheck source=/dev/null
    source "$SCRIPT_DIR/../build_config.sh"
    if type aces_program_load_env >/dev/null 2>&1; then
        aces_program_load_env || exit 1
    else
        # Written by an older ./configure, which knew only modules.
        aces_load_modules "$ACES_PROGRAM_MODULES"
    fi
    PYACES_FC=${PYACES_FC:-${ACES_PROGRAM_FC:-}}
    PYACES_CC=${PYACES_CC:-${ACES_PROGRAM_CC:-}}
else
    aces_load_modules "intel/2025.1.0 openmpi/5.0.7 python/3.12"
fi
: "${MKLROOT:?is unset -- the loaded modules provide no Intel MKL}"
# Fortran compiler for every pyaces object and the link: PYACES_FC (../build.sh
# passes ./configure's --fortran choice), else ifx, else ifort.
if [ -z "${PYACES_FC:-}" ]; then
    if command -v ifx >/dev/null 2>&1; then PYACES_FC=ifx; else PYACES_FC=ifort; fi
fi
command -v "$PYACES_FC" >/dev/null 2>&1 || { echo "$PYACES_FC is not on PATH" >&2; exit 1; }
# C compiler for the f2py module and fortranobject.c (plain C, no MPI):
# PYACES_CC (../build.sh passes ./configure's choice), else icx, else gcc.
if [ -z "${PYACES_CC:-}" ]; then
    if command -v icx >/dev/null 2>&1; then PYACES_CC=icx; else PYACES_CC=gcc; fi
fi
command -v "$PYACES_CC" >/dev/null 2>&1 || { echo "$PYACES_CC is not on PATH" >&2; exit 1; }
echo "compilers: $(command -v $PYACES_FC), $(command -v $PYACES_CC)"
# The globs and sorts below set archive member and -l order, and with them which
# copy of a multiply-defined routine the link picks. Collate bytewise so that
# does not change with the caller's locale (PBS jobs often run with none).
export LC_ALL=C

WORK=$SCRIPT_DIR
MAIN=$WORK/Main
PYF=$WORK/a2_pyf
ACES=$SCRIPT_DIR/../aces2
NUMPY_INC=$(python3 -c "import numpy; print(numpy.get_include())")
PY_INC=$(python3 -c "import sysconfig; print(sysconfig.get_path('include'))")
# The extension suffix (cpython-312-x86_64-linux-gnu.so, ...) belongs to the
# interpreter doing the building; a hard-coded one only imports under 3.12.
EXT_SUFFIX=$(python3 -c "import sysconfig; print(sysconfig.get_config_var('EXT_SUFFIX'))")
# fortranobject.c/.h ship inside numpy itself, so ask the interpreter that is
# actually being built against rather than hardcoding one site's install path.
F2PY_SRC=$(python3 -c "import numpy, os; print(os.path.join(os.path.dirname(numpy.__file__), 'f2py', 'src'))")
MKL=$MKLROOT/lib/intel64
# oneAPI's own layout has the libraries directly under lib/ on some installs.
[ -d "$MKL" ] || MKL=$MKLROOT/lib

cd $MAIN
rm -rf gen build
mkdir -p build

# The Python interface is exactly the subroutines in these files: f2py scans
# them and wraps every routine it finds, taking names, argument types and
# intents from the source itself (Cf2py lines, e.g. "Cf2py intent(out) Length").
# There is no .pyf. The old Main/aces2.pyf was passed alongside these files,
# but f2py then built the module twice and the source scan overwrote the .pyf
# one, so its declarations never took effect. Passing EVERY a2_pyf source
# would wrap internal helpers too (and their all-caps F77 names hit a
# case-mangling mismatch), so only list files whose routines are meant to be
# called from Python.
PYF_SOURCES="$MAIN/init.F $PYF/dgetrecpy.F $PYF/igetrecpy.F $PYF/dputrecpy.F \
    $PYF/iputrecpy.F $PYF/cgetrecpy.F $PYF/cputrecpy.F $PYF/getlstpy.F \
    $PYF/putlstpy.F $PYF/getlstdimpy.F $PYF/getallpy.F $PYF/putallpy.F \
    $PYF/getalldimpy.F $PYF/getreclenpy.F \
    $PYF/get1ehpy.F $PYF/get2ehpy.F $PYF/buildhbar.F $PYF/runints.F \
    $PYF/runscf.F $PYF/runcc.F $PYF/runhbar.F $PYF/runprops.F $PYF/runpccd.F \
    $PYF/runee.F $PYF/rundirmp2.F $PYF/runintgrt.F $PYF/rungrads.F \
    $PYF/acesjafin.F $PYF/acesjainit.F"

# Full source list for compilation+linking (everything the above call, plus
# their internal Fortran-level dependencies, actually need at link time).
SOURCES=""
for f in $PYF/*.F; do
    base=$(basename "$f" .F)
    case "$base" in
        run1props|run) continue ;;
    esac
    SOURCES="$SOURCES $f"
done
SOURCES="$SOURCES $MAIN/init.F $MAIN/aces2_main.F $WORK/aux_pyaces/*.F"

echo "=== step 1: f2py generate wrappers ==="
python3 -m numpy.f2py $PYF_SOURCES -m aces2py --build-dir gen > $WORK/f2py_gen.log 2>&1

# f2py's F_FUNC(f,F) macro uses "f" (whatever case the Fortran source used
# for the routine name) as its lowercase form, assuming the compiler
# preserves source case. ifort/gfortran always fold external symbols to
# lowercase regardless of source case, so any routine not written in
# all-lowercase source (e.g. "Subroutine Init()") ends up with a mismatched
# undefined symbol at import time (e.g. "Init_" instead of "init_"). Force
# the first F_FUNC/F_FUNC_US argument to lowercase to match reality.
sed -i -E 's/(F_FUNC(_US)?\()([A-Za-z0-9_]+)(,)/\1\L\3\E\4/g' gen/aces2pymodule.c

echo "=== step 2: compile C sources ==="
$PYACES_CC -DNDEBUG -fPIC -O2 -I. -I$NUMPY_INC -I$PY_INC -I$F2PY_SRC \
    -c gen/aces2pymodule.c -o build/aces2pymodule.o
$PYACES_CC -DNDEBUG -fPIC -O2 -I. -I$NUMPY_INC -I$PY_INC -I$F2PY_SRC \
    -c $F2PY_SRC/fortranobject.c -o build/fortranobject.o

echo "=== step 3: compile Fortran sources ==="
# -DF_64BIT as aces2's makefiles set it for -i8, so aces2's headers (maxbasfn.par,
# mxcbf.par, ...) mean the same here as in the archives linked below. The
# wrappers call aces2's own getrec/putrec/getlst/putlst/getall/putall/getcrec/
# putcrec; renamed a2_* copies of them were dropped on 2026-11-27 (T-27).
FFLAGS="-diag-disable=10448 -i8 -fPIC -fp-model strict -O1 -assume minus0 -D__fortran -D__fortran77 -D_INTEL -D_RECL_IS_WORDS_ -DF_64BIT -I$ACES/include -I$ACES/acescore/include -I. -FI"

for f in $SOURCES; do
    base=$(basename "$f" .F)
    echo "compiling $base"
    $PYACES_FC $FFLAGS -c "$f" -o build/${base}.o
done
$PYACES_FC $FFLAGS -c gen/aces2py-f2pywrappers.f -o build/aces2py-f2pywrappers.o

echo "=== step 4: link ==="
# aces2 is ~150 module libraries that were never meant to share a link unit:
# the same routine name is defined in several of them with different code
# behind it (vcc's DRAOLAD is not vee's). The classic build gets away with it
# because each executable links only its own ACES_LINK_LISTS entry, in order.
# One .so cannot: a name means one thing, and whichever archive the linker
# reaches first wins for everybody. Until 2026-11 this link put all ~107
# archives in one group and held it together with ~60 hand-written renames;
# every collision they fixed was found by a test failing, several by an energy
# quietly coming out wrong (case 025 2.5e-5 off from rpa's CMPENG).
#
# Instead (T-01), each module pyaces enters is partially linked on its own
# (tools/partial.txt, tools/partial_link.py): `ld -r` over that module's
# ACES_LINK_LISTS entry in order, the way xMODULE is linked, then every code
# symbol except the entry points made local. Inside build/part_<module>.o each
# reference is bound as in the classic executable, and nothing in it can win
# or lose a name in the link below. COMMON blocks stay global, shared by the
# modules as they run one after another in this process. acescore is left out
# of the partial links (its SAVEd state must be one copy) and linked once here.
while read -r mod entries _; do
    case "$mod" in ''|'#'*) continue ;; esac
    python3 $WORK/tools/partial_link.py "$mod" "$entries" $ACES build/part_${mod}.o
done < $WORK/tools/partial.txt

# What is left is linked the way the classic build links any program:
# LIST_DEF_LIBS (libr libr_extn acesutil acescore tools) for the pyaces
# objects and acescore, the MPI stubs, then LDFLAGS_NUMLIBS (MKL first, then
# lb and linpack). Before 2026-11 lb's reference BLAS came ahead of MKL here.
# -Map records which member satisfied each reference; tools/collision_audit.py
# reads it.
$PYACES_FC -shared -nofor-main -o build/aces2py${EXT_SUFFIX} \
    build/*.o \
    -L$ACES/lib \
    -Wl,--start-group -llibr -llibr_extn -lacesutil -lacescore -ltools -lmpw -lmpistubs -Wl,--end-group \
    -L$MKL -Wl,--start-group -lmkl_intel_ilp64 -lmkl_lapack95_ilp64 -lmkl_sequential -lmkl_core -Wl,--end-group \
    -llb -llinpack -lpthread -Wl,-Map=build/aces2py.map

echo "=== step 5: test import ==="
cd build
python3 -c "import aces2py; print('IMPORT OK')"

# A call that binds to a COMMON block instead of a subroutine faults the moment
# it runs, and nothing else here notices it (see calls_into_data in the audit).
# It has no judgement call in it, so it fails the build.
python3 $WORK/tools/collision_audit.py --calls

# The rest of the audit: COMMON blocks in the partial objects named like a
# routine the module calls (latent in the classic executable too), and the
# routines several of the shared libraries define. Advisory only: it must not
# fail a build that otherwise linked.
echo "=== step 6: link-resolution audit ==="
python3 $WORK/tools/collision_audit.py || true
