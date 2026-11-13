      Subroutine Getallpy(Destn,Ndim,Irrep,Right_index)

C Read every irrep block of MO list Right_index with overall symmetry
C Irrep into Destn(1:Ndim), as getall(Z,Ndim,Irrep,list) does in
C ACES II. Getalldimpy gives the length the list needs. Nothing is
C read, and Destn is left as it was, if the list (or one of its
C blocks) does not exist or Ndim is shorter than that length: the
C check in getall is compiled only with _DASSERT, and without it
C getall runs past the end of Destn.

      Implicit None 

      Integer*8 Ndim
      Integer*8 Irrep
      Integer*8 Right_index
      Integer*8 Length
      Double Precision Destn(Ndim) 

      Call Getalldimpy(Irrep,Right_index,Length)
      If (Length .Lt. 0) Then
         Write(6,"(a,i4,a,i4,a)") " @Getallpy: list ",Right_index,
     +         " with symmetry ",Irrep," does not exist"
         Return
      Endif
      If (Ndim .Lt. Length) Then
         Write(6,"(a,i12,a,i12)") " @Getallpy: Ndim is ",Ndim,
     +         ", the list needs ",Length
         Return
      Endif

      Call A2_getall(Destn,Length,Irrep,Right_index)

      Return
      End
