 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !!
 !!    Copyright (c) 2018-2026, Universita' di Padova, Manuele Faccenda
 !!    All rights reserved.
 !!
 !!    This software package was developed at:
 !!
 !!         Dipartimento di Geoscienze
 !!         Universita' di Padova, Padova         
 !!         via Gradenigo 6,            
 !!         35131 Padova, Italy 
 !!
 !!    project:    ECOMAN
 !!    funded by:  ERC StG 758199 - NEWTON
 !!
 !!    ECOMAN is free software package: you can redistribute it and/or modify
 !!    it under the terms of the GNU General Public License as published
 !!    by the Free Software Foundation, version 3 of the License.
 !!
 !!    ECOMAN is distributed WITHOUT ANY WARRANTY; without even the implied
 !!    warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 !!    See the GNU General Public License for more details.
 !!
 !!    You should have received a copy of the GNU General Public License
 !!    along with ECOMAN. If not, see <http://www.gnu.org/licenses/>.
 !!
 !!
 !!    Contact:
 !!        Manuele Faccenda    [manuele.faccenda@unipd.it]
 !!        Brandon VanderBeek  [brandon.vanderbeek@unipd.it]
 !!
 !!
 !!    Main development team:
 !!        Manuele Faccenda    [manuele.faccenda@unipd.it]
 !!        Brandon VanderBeek  [brandon.vanderbeek@unipd.it]
 !!        Albert de Montserrat Navarro
 !!        Jianfeng Yang   
 !!
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------

   SUBROUTINE read_input_file(cijkl_dir,output_dir)

   USE comvar

   IMPLICIT NONE

   INTEGER :: i,dum(3)
   CHARACTER (len=500) :: cijkl_dir,output_dir,command
   CHARACTER(200) :: arg,inputfilename,str

   DO i = 1, iargc()
      CALL getarg(i, arg)
      if(i==1) inputfilename = arg
   END DO
 
   OPEN(unit=15,file=inputfilename,status='old',action='read')

   !Input files directory
   write(*,*)
   write(*,"(a)"),'********************************************************'
   write(*,"(a)"),'********************************************************'
   write(*,*)
   write(*,"(a,a)"),' READING INPUT FILE: ',trim(inputfilename)
   write(*,*)
   call read_par_char(15,cijkl_dir) ; write(*,"(a,a)"),' Cijkl  directory: ',trim(cijkl_dir)
   write(*,*)
   call read_par_char(15,output_dir); write(*,"(a,a)"),' Output directory: ',trim(output_dir)
   write(*,*)

   command = 'mkdir -p "'//trim(output_dir)//'"'
   CALL SYSTEM(command)
   write(*,*)
   write(*,"(a)"),'--------------------------------------------------------'
   write(*,*)

   !Input files min,step,max, output frequency, max. time (in Myr) in
   !steady-state conditions
   write(*,"(a)"),' INPUT - OUTPUT FILES'
   write(*,*)
   call read_par_int(15,Tinit) ; write(*,"(a,i5)"),' Tinit :       ',Tinit
   call read_par_int(15,Tstep) ; write(*,"(a,i5)"),' Tstep :       ',Tstep
   call read_par_int(15,Tend)  ; write(*,"(a,i5)"),' Tend  :       ',Tend
   write(*,*)
   write(*,"(a)"),'--------------------------------------------------------'
   write(*,*)

   !Lagrangian fields
   call read_par_int(15,Lagrangian)
   call read_par_double(15,ln_fse_min)  
   call read_par_int(15,uppermantlemod)
   call read_par_int(15,rocktypemod)
   call read_par_int(15,fse3Dmod)
   call read_par_int(15,fseminmod)
   call read_par_int(15,fsemaxmod)
   call read_par_int(15,TIaxismod)
   call read_par_int(15,vpmaxmod)
   call read_par_int(15,dvsmaxmod)
   if(Lagrangian /= 0) then
      write(*,*)
      write(*,"(a)"),' LAGRANGIAN AGGREGATES VISUALIZATION IS ACTIVE'
      write(*,*)
      write(*,"(a,f6.2)"),' ln_fse_min : ',ln_fse_min
      write(*,"(a,i1)")  ,' uppermantlemod :  ',uppermantlemod
      write(*,"(a,i1)")  ,' rocktypemod :     ',rocktypemod
      write(*,"(a,i1)")  ,' fse3Dmod :        ',fse3Dmod
      write(*,"(a,i1)")  ,' fseminmod :       ',fseminmod
      write(*,"(a,i1)")  ,' fsemaxmod :       ',fsemaxmod
      write(*,"(a,i1)")  ,' TIaxismod :       ',TIaxismod
      write(*,"(a,i1)")  ,' vpmaxmod :        ',vpmaxmod
      write(*,"(a,i1)")  ,' dvsmaxmod :       ',dvsmaxmod
      write(*,*)
      write(*,"(a)"),'--------------------------------------------------------'
   end if

   !SPO modelling
   call read_par_int(15,spomod)
   
   !Eulerian fields
   call read_par_int(15,Eulerian)
   call read_par_double(15,n1first)  
   call read_par_double(15,n1last)  
   call read_par_int(15,nx11)
   call read_par_double(15,n2first)  
   call read_par_double(15,n2last)  
   call read_par_int(15,nx21)
   call read_par_double(15,n3first)  
   call read_par_double(15,n3last)  
   call read_par_int(15,nx31)
   !The SPO tensors are computed with the Lagrangian aggregates
   if(spomod > 0 .and. Eulerian /= 0 .and. Lagrangian == 0) then
      write(*,"(a)") ' WARNING : spomod > 0 needs the Lagrangian aggregates. Set Lagrangian = 1'
      Lagrangian = 1
   end if
   !This line is missing in the input files of previous versions: use the Yin-Yang grids
   call read_par_char(15,str)
   IF(INDEX(str,'icofact') > 0) THEN
      read(str,*) icofact
      !The grid cannot be finer than the aggregates
      IF(icofact > 0d0 .AND. icofact < 1d0) THEN
         write(*,"(a)") ' WARNING : icofact < 1. Set icofact = 1'
         icofact = 1d0
      END IF
   ELSE
      icofact = 0d0
      BACKSPACE(15)
   END IF

   call read_par_int(15,vpvsmod)
   call read_par_int(15,dvpvsmod)
   if(vpvsmod == 0 .and. dvpvsmod > 0) write(*,"(a)"),'WARNING: dvpvsmod is > 0, but vpvsmod is = 0, so no dVp and dVs will be printed' 
   if(vpvsmod < 0 .or. vpvsmod > 5 .or. dvpvsmod < 0 .or. dvpvsmod > 5) then
      write(*,"(a)"),'ERROR: vpvsmod and dvpvsmod must be between 0 and 5'
      stop
   end if
   call read_par_int(15,zoeppritzmod)

   call read_par_double(15,cosx1)
   call read_par_double(15,cosx2)
   call read_par_double(15,cosx3)

   call read_par_int(15,nx1ref)
   call read_par_int(15,nx3ref)

   call read_par_int(15,radialmod)

   call read_par_int(15,azimod)
   call read_par_double(15,aziscalex1)
   call read_par_double(15,aziscalex2)
   call read_par_double(15,aziscalex3)

   call read_par_int(15,reflectmod)
   call read_par_int(15,replicateZmod)
   call read_par_int(15,specfem3Dmod)
   call read_par_int(15,psitomomod)
   call read_tomo_input
   if(Eulerian /= 0) then 
      write(*,*)
      write(*,"(a)"),' EULERIAN GRIDDING AND VISUALIZATION IS ACTIVE'
      write(*,*)
      if(icofact > 0d0) write(*,"(a,f6.2,a)"),' icofact :     ',icofact,' (only for global models)'
      write(*,"(a,i1)"),' vpvsmod :         ',vpvsmod
      if(vpvsmod == 2) write(*,"(a,f6.2,a,f6.2,a,f6.2,a)"),' cosx1 = ',cosx1,', cosx2 = ',cosx2,', cosx3 = ',cosx3,' (deg)'
      write(*,"(a,i1)"),' dvpvsmod :        ',dvpvsmod
      if(dvpvsmod == 2)      write(*,"(a,i5)"),' nx1ref :      ',nx1ref
      if(dvpvsmod == 2)      write(*,"(a,i5)"),' nx3ref :      ',nx3ref
      write(*,"(a,i1)"),' zoepptrizmod :    ',zoeppritzmod
      write(*,"(a,i1)"),' radialmod :       ',radialmod
      write(*,"(a,i1)"),' azimod :          ',azimod
      write(*,"(a,i2)"),' reflectmod :     ',reflectmod
      write(*,"(a,i1)"),' replicateZmod :   ',replicateZmod
      write(*,"(a,i1)"),' specfem3Dmod :    ',specfem3Dmod
      write(*,"(a,i1)"),' psitomomod :      ',psitomomod
      if(tomomod > 0) then
         write(*,"(a,i1)"),' tomomod :         ',tomomod
         write(*,"(a,i0)"),' tomolmax :        ',tomolmax
         if(tomomod == 2) write(*,"(a,i0,3a)"),' tomodvsmodel :    ',tomodvsmodel,' (',trim(velname(tomodvsmodel)),')'
         write(*,"(a,100f7.1)"),' tomodep (km) : ',tomodep(1:tomondep)
         if(tomomod == 2) write(*,"(a,a)"),' tomofile :        ',trim(tomofile)
         if(tomomod == 2) write(*,"(8a)"),' tomovs, tomoxi, tomoazi, tomophi : ',trim(tomovs),', ',trim(tomoxi),', ',trim(tomoazi),', ',trim(tomophi)
      end if
      write(*,*)
      write(*,"(a)"),'--------------------------------------------------------'
   end if

   write(*,*)
   write(*,"(a)"),'********************************************************'
   write(*,"(a)"),'********************************************************'
   write(*,*)

   CLOSE(15)

   END SUBROUTINE read_input_file

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Comparison with tomography models: optional lines at the end of the    !!!
!!! input file, recognised by the name after #, in any order               !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE read_tomo_input

   USE comvar, ONLY : tomomod,tomolmax,tomondep,tomodep,tomodvsmodel,tomofile,tomovs,tomoxi,tomoazi,tomophi

   IMPLICIT NONE

   INTEGER :: i,ier,ier1
   CHARACTER(800) :: str
   CHARACTER(500) :: val
   CHARACTER(20) :: name

   tomomod = 0 ; tomolmax = 20 ; tomondep = 0 ; tomodvsmodel = 3
   tomofile = 'none' ; tomovs = 'none' ; tomoxi = 'none' ; tomoazi = 'none' ; tomophi = 'none'

   DO
      READ(15,"(a)",IOSTAT=ier) str
      IF(ier /= 0) EXIT
      i = INDEX(str,'# tomo',BACK=.TRUE.)
      IF(i < 2) CYCLE
      IF(LEN_TRIM(str(1:i-1)) == 0) CYCLE
      name = ' '
      READ(str(i+1:),*,IOSTAT=ier1) name
      IF(INDEX(name,':') > 0) name = name(1:INDEX(name,':')-1)
      val = ADJUSTL(str(1:i-1))
      ier1 = 0
      SELECT CASE(TRIM(name))
         CASE('tomomod')  ; READ(val,*,IOSTAT=ier1) tomomod
         CASE('tomolmax') ; READ(val,*,IOSTAT=ier1) tomolmax
         CASE('tomodvsmodel')
            READ(val,*,IOSTAT=ier1) tomodvsmodel
            IF(tomodvsmodel < 3 .OR. tomodvsmodel > 5) ier1 = 1
         CASE('tomofile') ; tomofile = val
         CASE('tomovs')   ; tomovs = val
         CASE('tomoxi')   ; tomoxi = val
         CASE('tomoazi')  ; tomoazi = val
         CASE('tomophi')  ; tomophi = val
         CASE('tomodep')
            tomondep = 0
            DO i=1,SIZE(tomodep)
               READ(val,*,IOSTAT=ier1) tomodep(1:i)
               IF(ier1 /= 0) EXIT
               tomondep = i
            END DO
            ier1 = 0
            IF(tomondep == 0) ier1 = 1
            DO i=2,tomondep
               IF(tomodep(i) <= tomodep(i-1)) ier1 = 1
            END DO
         CASE DEFAULT ; ier1 = 1
      END SELECT
      IF(ier1 /= 0) THEN
         write(*,"(2a)") ' ERROR : wrong line in the input file: ',TRIM(str)
         IF(TRIM(name) == 'tomosv') write(*,"(a)") ' tomosv is now tomodvsmodel: 3 (Vsv), 4 (Vsh) or 5 (Voigt average Vs), as dvpvsmod'
         IF(TRIM(name) == 'tomodvsmodel') write(*,"(a)") ' tomodvsmodel must be 3 (Vsv), 4 (Vsh) or 5 (Voigt average Vs), as dvpvsmod'
         IF(TRIM(name) == 'tomodep') write(*,"(a)") ' The depths (km) must be increasing'
         stop
      END IF
   END DO

   IF(tomomod > 0 .AND. (tomondep == 0 .OR. tomolmax < 2)) THEN
      write(*,"(a)") ' ERROR : tomomod > 0 needs tomodep (depths in km) and tomolmax >= 2'
      stop
   END IF

   END SUBROUTINE read_tomo_input
