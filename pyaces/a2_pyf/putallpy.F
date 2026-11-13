      Subroutine Putallpy(Source,Ndim,Irrep,Right_index)

C Write every irrep block of MO list Right_index with overall
C symmetry Irrep from Source(1:Ndim), as putall(Z,Ndim,Irrep,list)
C does in ACES II. Getalldimpy gives the length the list needs.
C Nothing is written if the list (or one of its blocks) does not
C exist or Ndim is shorter than that length (putall would read past
C the end of Source).

      Implicit None 

      Integer*8 Ndim
      Integer*8 Irrep
      Integer*8 Right_index
      Integer*8 Length
      Double Precision Source(Ndim) 

      Call Getalldimpy(Irrep,Right_index,Length)
      If (Length .Lt. 0) Then
         Write(6,"(a,i4,a,i4,a)") " @Putallpy: list ",Right_index,
     +         " with symmetry ",Irrep," does not exist"
         Return
      Endif
      If (Ndim .Lt. Length) Then
         Write(6,"(a,i12,a,i12)") " @Putallpy: Ndim is ",Ndim,
     +         ", the list needs ",Length
         Return
      Endif

      Call A2_putall(Source,Length,Irrep,Right_index)

      Return
      End
