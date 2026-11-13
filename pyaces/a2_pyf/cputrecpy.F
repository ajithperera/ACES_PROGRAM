      Subroutine Cputrecpy(Name,Length,Source)

      Implicit None

      Integer*8 Flag
      Integer*8 Length
      Character*6 File
      Character*8 Name
C Source holds Length characters (assumed length: Character*8 here passed
C only the first 8 and stored whatever followed them in memory). At most
C 8192 characters: a2_putcrec copies them into a 1024-word buffer with
C no check of its own.
      Character*(*) Source

      If (Length .Lt. 1 .Or. Length .Gt. 8192) Then
         Write(6,"(a,a,a,I8,a)") "@CPUTRECPY: record ", Name,
     &      " length ", Length, " is not in 1..8192"
         Call aces_exit(1)
      Endif
      If (Length .Gt. Len(Source)) Then
         Write(6,"(a,a,a,I8,a,I8)") "@CPUTRECPY: record ", Name,
     &      " length ", Length, " exceeds the string's ", Len(Source)
         Call aces_exit(1)
      Endif

      Flag = 20
      File = "JOBARC"
      Call A2_putcrec(Flag,File,Name,Length,Source)
     
      Return
      End

      
