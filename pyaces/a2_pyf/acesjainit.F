      Subroutine Acesjainit()

      Implicit None

C aces_init_rte first: it sets the direct-access record length that
C aces_ja_init opens JOBARC with. Init() has done it already in most
C processes; a process that only reads JOBARC (the parent of an
C optimization, T-28) has not. It only sets constants, so a second call
C is harmless.
      Call Aces_init_rte()
      Call Aces_ja_init()

      Return
      End
