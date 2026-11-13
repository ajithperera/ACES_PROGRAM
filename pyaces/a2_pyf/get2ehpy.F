      Subroutine Get2ehpy(Name,Dest,Ndim)

C Two-electron integrals (pq|rs) as a full Ndim**4 array, column major
C (Dest(p,q,r,s)), every permutation filled in. Name is "2elints".
C Ndim must be NBASTOT. The basis is the one of Get1ehpy: SO functions
C in irrep order with symmetry, AO without. Run Init and Runints (or a
C later stage) first. Nothing is written into Dest if the name is
C unknown, Ndim is wrong or there is no IIII file; integral files from
C another basis leave Dest zero.

      Implicit None

      Integer*8 Flag
      Integer*8 Length
      Integer*8 Ndim
      Integer*8 Nao
      Integer*8 I
      Integer*8 Ierr

      Double Precision Dest(Ndim*Ndim*Ndim*Ndim)

      Character*80 Name
      Character*6 File
      Character*8 Label

      Flag = 0
      File = "JOBARC"
      Call A2_getrec(Flag,File,"NBASTOT",Length,I)
      If (Length .Gt. 0) Then
         Flag = 1
         Call A2_getrec(Flag,File,"NBASTOT",Length,Nao)
      Else
         Write(6,"(a,a)")" @Get2ehpy: NBASTOT is not in JOBARC; run",
     +                   " Init first"
         Return
      Endif

      If (Ndim .Ne. Nao) Then
         Write(6,"(a,i6,a,i6)") " @Get2ehpy: Ndim is ", Ndim,
     +                          ", NBASTOT is ", Nao
         Return
      Endif

      If (Name(1:7) .Eq. "2elints") Then
         Label = 'TWOELSUP'
      Else
         Write(6,"(3a)") " @Get2ehpy: unknown integral name '",
     +                   Name(1:Len_trim(Name)), "' (2elints)"
         Return
      Endif

      Call Get2EInts(Label,Dest,Nao,Ierr)
      If (Ierr .Eq. 1) Then
         Write(6,"(a)") " @Get2ehpy: an integral index is outside the"
     +                  //" basis; the integral files are from another"
     +                  //" basis"
      Elseif (Ierr .Eq. 2) Then
         Write(6,"(a)") " @Get2ehpy: there is no IIII file; run"
     +                  //" Runints first"
      Endif

      Return
      End
