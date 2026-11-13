C*************************************************************
      subroutine Get2EInts(Label,G2,Nao,Ierr)
C
C     Two-electron integrals (pq|rs), every permutation filled in,
C     from the integral files IIII, IJIJ, IIJJ and IJKL in the
C     current directory (the ones that exist; without symmetry only
C     IIII is written). The indices are those of the files, i.e. the
C     SO basis with the functions in irrep order (the basis of
C     Get1ehpy and SCFEVCA0); without symmetry the AO basis.
C
C     Each record holds ilnbuf = 600 integrals, the length vmol and
C     the ERD driver write and vscf reads. The files are read on a
C     free unit (not one ACES II may have open) and closed again.
C     Ierr: 0 on success; 1 if an index is outside 1..Nao (the file
C     belongs to another basis), G2 is then zero; 2 if IIII is
C     missing, G2 is then not touched.
C
C*************************************************************
      implicit None
c
      Integer ilnbuf
      Parameter (ilnbuf = 600)
      Logical FileExist, Opened
      Character*4 filename(4)
      Character*8 Label
#include "machsp.com"
      Integer Nao, Ierr
      Double Precision G2(Nao,Nao,Nao,Nao)
      Double Precision buf(ilnbuf)
      Integer Ibuf(ilnbuf)
      Integer Nut, Ifile, Lu, Int
      Integer Ix, Jx, Kx, Lx
      Double Precision X
c
      filename(1)='IIII'
      filename(2)='IJIJ'
      filename(3)='IIJJ'
      filename(4)='IJKL'
c
      Ierr = 0
      inquire(file=filename(1),exist=FileExist)
      if (.not. FileExist) then
         Ierr = 2
         return
      endif
      Call Dzero(G2,Nao*Nao*Nao*Nao)
c
c     A unit nothing has open.
      Lu = 90
      Opened = .true.
      do while (Opened)
         Lu = Lu + 1
         inquire(unit=Lu,opened=Opened)
      end do
c
      do 10 ifile=1,4
         inquire(file=filename(ifile),exist=FileExist)
         if (.not. FileExist) goto 10
         open(unit=Lu,file=filename(ifile),form='UNFORMATTED',
     &        access='SEQUENTIAL')
         rewind Lu
         call locate(Lu,Label)
         nut = ilnbuf
         do while (nut.eq.ilnbuf)
            read(Lu) buf, ibuf, nut
            do int = 1, nut
               ix=iand(ibuf(int),ialone)
               jx=iand(ishft(ibuf(int),-ibitwd),ialone)
               kx=iand(ishft(ibuf(int),-2*ibitwd),ialone)
               lx=iand(ishft(ibuf(int),-3*ibitwd),ialone)
               if (min(ix,jx,kx,lx).lt.1 .or.
     &             max(ix,jx,kx,lx).gt.Nao) then
                  Ierr = 1
                  close(Lu)
                  Call Dzero(G2,Nao*Nao*Nao*Nao)
                  return
               endif
               x = buf(int)
               G2(ix,jx,kx,lx)=x
               G2(jx,ix,kx,lx)=x
               G2(ix,jx,lx,kx)=x
               G2(jx,ix,lx,kx)=x
               G2(kx,lx,ix,jx)=x
               G2(lx,kx,ix,jx)=x
               G2(kx,lx,jx,ix)=x
               G2(lx,kx,jx,ix)=x
            end do
         end do
         close(Lu)
 10   continue
      return
      end
