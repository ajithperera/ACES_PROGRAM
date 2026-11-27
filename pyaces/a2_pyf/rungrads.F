#include "flags.h"
      Subroutine Rungrads(Iuhf)
C
C Single-point analytic gradient, the modules xaces2 runs for it
C (aces2/aces2/job_control.F, Single_point_gradient):
C   SCF:      Scf_eneg, then Scf_anlytcl_grad: xvdint
C   post-SCF: Scf_eneg, xvprops, Prep4_post_scf (xvtran, xintprc),
C             Post_scf_eneg (xvcc), then Post_scf_anlytcl_grad:
C             xlambda, xdens, xanti, xbcktrn, xvdint
C The GRADIENT record (3*NATOMS, computational order) is left in JOBARC.
C
C Vdens, Anti, Bcktrn and Vdint start with CRAPSI and end with aces_fin,
C as their classic programs do (T-28): each one re-opens JOBARC and the
C lists from disk. Vdint closes JOBARC last; it is opened again here so
C the records can be read afterwards, as after the other Run* entries.
C
C Not covered (the classic driver does more): DFT and KS gradients
C (xintgrt, xvksdint), frozen-core gradients with NDROPGEO (runchg,
C stopped below), GAMESS (xscfgrd) and ERD (xerdgrad) derivative
C integrals, FNO, the Hessian an optimization can ask for (EVAL_HESS).
C
      Implicit None
      Integer*8 Iuhf
      Integer Ndrgeo
      Logical Opened

#include "icore.com"
#include "istart.com"
#include "flags.com"
#include "flags2.com"
#include "machsp.com"
#include "jobarc.com"

C Routes the classic driver takes that this one does not: stop rather
C than return a gradient from the wrong programs.
C NDROPGEO: frozen-core gradients, for which the classic driver swaps
C JOBARC files and runs xvtran/xintprc again in the full space (runchg).
      Ndrgeo = 0
      Call Getrec(-1,"JOBARC","NDROPGEO",1,Ndrgeo)
      If (Ndrgeo .Ne. 0)
     &   Call Rungrads_stop("frozen-core (DROPMO) gradients")
      If (Iflags(h_IFLAGS_calc) .Eq. 42)
     &   Call Rungrads_stop("ACCSD(T) gradients (xlcct)")
      If (Iflags2(153) .Ne. 0)
     &   Call Rungrads_stop("DFT gradients (xintgrt, xvksdint)")
      If (Iflags(h_IFLAGS_excite) .Ne. 0)
     &   Call Rungrads_stop("EOM (EXCITE) gradients")
      If (Iflags(h_IFLAGS_integrals) .Eq. 6)
     &   Call Rungrads_stop("INTEGRALS=ERD (xerdints, xerdgrad)")
      If (Iflags2(h_IFLAGS2_direct) .Eq. 1)
     &   Call Rungrads_stop("DIRECT=ON (no xvmol; xscfgrd)")
      If (Iflags2(h_IFLAGS2_grad_calc) .Eq. 2)
     &   Call Rungrads_stop("GRAD_CALC=NUMERICAL")
C opt_anyltcl.F computes a Hessian (xvdint, xcphf) in the first cycle
C when EVAL_HESS is 0, and every EVAL_HESS cycles when it is positive.
      If (Iflags2(h_IFLAGS2_geom_opt) .Ne. 0 .And.
     &    Iflags(h_IFLAGS_eval_hess) .Ge. 0)
     &   Call Rungrads_stop("EVAL_HESS (Hessians in an optimization)")

C What the classic driver's rmfiles removes before each optimization
C cycle after the first; nothing is there before a single point.
      Call Aces_io_remove(50,'MOINTS')
      Call Aces_io_remove(51,'GAMLAM')
      Call Aces_io_remove(52,'MOABCD')
      Call Aces_io_remove(53,'DERINT')
      Call Aces_io_remove(54,'DERGAM')

C Always from the integrals: in an optimization JOBARC already holds the
C previous cycle's SCF, at the old geometry.
      Call Ints_(Icore(i0),Icrsiz,Iuhf)
      Call V2ja(icore(i0),Icrsiz,Iuhf)
      Call Vscf(Icore(i0),Icrsiz,Iuhf)

      If (Iflags(h_IFLAGS_calc) .Gt. 0) Then
C xvprops: the single-point gradient runs it, opt_anyltcl.F does not
C (unless EXCITE asks for it, which Rungrads does not cover).
         If (Iflags2(h_IFLAGS2_geom_opt) .Eq. 0)
     &      Call Props(Icore(i0),Icrsiz/Iintfp,Icore(i0),Icrsiz)
         Call aces_init_chemsys()
         Call Vtran(icore(i0),Icrsiz,Iuhf)
         Call aces_init_chemsys()
         Call Init_legacies()
         Call Intproc(icore(i0),Icrsiz,Iuhf)
C intprc's focklist leaves FOCKCD open on unit 99, which the end of the
C xintprc process closes. Vdens (putnatorboccs) writes formatted to
C unit 99 expecting it closed: an ROHF optimization stopped there.
         Inquire(Unit=99, Opened=Opened)
         If (Opened) Close(99)
         Call Vcc(icore(i0),Icrsiz,Iuhf)
C Post_scf_anlytcl_grad skips xlambda when IFLAGS(87) is set.
         If (Iflags(87) .Eq. 0) Call Vlambda(icore(i0),Icrsiz,Iuhf)
         Call Vdens
         Call Anti
         Call Bcktrn
      Endif
      Call Vdint

      Call aces_ja_init

      Return
      End

