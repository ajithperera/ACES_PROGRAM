      Subroutine Getalldimpy(Irrep,Right_index,Length)

C The total length of every irrep block of MO list Right_index with
C overall symmetry Irrep, i.e. the Ndim Getallpy/Putallpy need. It is
C worked out the way getall/putall walk the list (IRPDPD by ISYTYP), and
C each block they would read must exist with the matching shape.
C Length is -1 if Irrep or Right_index is out of range, if the list's
C distribution types are not set, or if a block is missing or has
C another shape.

      Implicit None

#include "lists.com"
#include "syminf.com"
#include "sympop.com"

      Integer*8 Irrep
      Integer*8 Right_index
      Integer*8 Length
Cf2py intent(out) Length
      Integer Irrepr, Irrepl, Numdis, Dissiz, Lst

      Length = -1
      If (Irrep .Lt. 1 .Or. Irrep .Gt. Nirrep .Or. Nirrep .Gt. 8)
     +   Return
      If (Right_index .Lt. 1 .Or. Right_index .Gt. _MAX_IO_FAMS) Return
      Lst = Right_index
      If (Isytyp(1,Lst) .Lt. 1 .Or. Isytyp(1,Lst) .Gt. 22 .Or.
     +    Isytyp(2,Lst) .Lt. 1 .Or. Isytyp(2,Lst) .Gt. 22) Return

      Length = 0
      Do Irrepr = 1, Nirrep
         Irrepl = Dirprd(Irrepr,Irrep)
         Numdis = Irpdpd(Irrepr,Isytyp(2,Lst))
         Dissiz = Irpdpd(Irrepl,Isytyp(1,Lst))
         If (Numdis .Gt. 0) Then
            If (moio(Irrepr,Lst) .Lt. 1 .Or.
     +          moiosz(Irrepr,Lst) .Ne. Dissiz .Or.
     +          moiods(Irrepr,Lst) .Lt. Numdis) Then
               Length = -1
               Return
            Endif
            Length = Length + Numdis*Dissiz
         Endif
      Enddo

      Return
      End
