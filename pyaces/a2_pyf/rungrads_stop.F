C Rungrads' message for a route it does not run (kept out of rungrads.F,
C which f2py scans: every routine there becomes part of the module).
      Subroutine Rungrads_stop(What)
      Implicit None
      Character*(*) What
      Write(6,"(3a)") " @RUNGRADS: ", What,
     &                " are not supported by Rungrads; run xaces2"
      Call Aces_exit(1)
      End
