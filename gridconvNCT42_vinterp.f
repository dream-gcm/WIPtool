       program gridconvNCT42_vinterp
       implicit none
       include 'netcdf.inc'

c----------------------------------------------------------------
c Adapted from Nick's code 'gridpress.f'
c
c leroux.ste@gmail.com
c----------------------------------------------------------------
c NOTES:
c This pg reads netcdf files prepared from nc2model.csh
c and interpolates in the vertical
c to 10 equally spaced sigma levels for the model.
c
c The output file fort.33 is a binary file where data is ordered to be read
c  by the next subroutine called: specan.f (the subroutine that does conversion to
c spectral space.)

c FYI:
c The format of the netcdf file must be:
c - Gaussian latitudes from North to South, LATdim=64. 
c - Longitudes (regular grid): LONdim = 128
c - Pressure levels: ordered from low to high pressure levels. (1000 hPa
c must be the LAST level in the array).
c You can have  less than 10 levels (in that case, linear extrapolation will 
c be performed).
c - The netcdf variables must be named "u","v","air","ght"
c Coordinate order in the input nc file is time,lev,lat,lon
c
c Imoprtant: If grid dimensions are modified in main program, they have
c to be modified also in the subroutine. Ex: nb of pressure levels
c levels in input file.
c----------------------------------------------------------------

	   
c INPUT
        character*40 fichinUWND,fichinVWND,fichinAIR,fichinGHT,fichinQ

        integer   xdim,ydim,tmp1,kdim,itr,i,j,k,tp,itimeID,ilevID,L
        integer   status,incID,ivID,iuID,iairID,ightID,iqID
        integer   ilonID,ilatID
        integer   lonid,latid,itiid,levelid,lonlen,latlen,itilen
        integer   levellen
        real xu,xv,xair,xght,nyr,xq
	    real xlon,xlat,xtime,xlevel,xtinit
        real scafU,addfU,scafV,addfV,scafAIR,addfAIR
        real scafGHT,addfGHT,diff,PS
        integer IYRMODYTM
        integer DAY1,DAY2,Ntotrec,start,count,iitt
        dimension start(4),count(4)


c dimension of the input netcdf files
        parameter (xdim=128,ydim=64,kdim=17,tmp1=1)


	  dimension xlon(xdim)
	  dimension xlat(ydim)
	  dimension xtime(tmp1)
	  dimension xlevel(kdim)
	
      dimension xu(xdim,ydim,kdim,tmp1)
      dimension xv(xdim,ydim,kdim,tmp1)
	  dimension xair(xdim,ydim,kdim,tmp1)
	  dimension xght(xdim,ydim,kdim,tmp1)
	  dimension xq(xdim,ydim,kdim,tmp1)			

c OUTPUT 
      integer mg,jg2,nl2
c dimension of the output netcdf files
	  parameter(mg=xdim,jg2=ydim,nl2=15)
	  real Gsigu,Gsigv,Gsigair,Gsigq
      real*8 WuDP,WvDP,WairDP,WqDP
      real*8 RNTAPE
		
	  real SP,GASCON,GA
      real DPSP
      real*8 WDPSP
	  dimension SP(mg,jg2,tmp1)
      dimension WDPSP(mg,jg2)
	  parameter (GASCON=287.0,GA=9.81)
	  
	  dimension Gsigu(mg,jg2,nl2,tmp1)
	  dimension Gsigv(mg,jg2,nl2,tmp1)
	  dimension Gsigair(mg,jg2,nl2,tmp1)
	  dimension Gsigq(mg,jg2,nl2,tmp1)
      dimension WuDP(mg,jg2,nl2)
	  dimension WvDP(mg,jg2,nl2)
      dimension WairDP(mg,jg2,nl2)
      dimension WqDP(mg,jg2,nl2)       
       
       
	     fichinUWND='fort.22'
         fichinVWND='fort.23'
         fichinAIR='fort.24'
         fichinGHT='fort.25'
         fichinQ='fort.26'
	
      REWIND 22
      REWIND 23
      REWIND 24
      REWIND 25	
      REWIND 26	




c =========================================================
c ------- check dims of input files vs local dimensions
        status = nf_open(fichinUWND,NF_NOWRITE,incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)

        status = nf_inq_varid(incID,'lon',ilonID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
		status = nf_inq_varid(incID,'lat',ilatID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
		status = nf_inq_varid(incID,'level',ilevID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)  
        status = nf_get_var_double(incID,ilonID,xlon)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
	    status = nf_get_var_double(incID,ilatID,xlat)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
	    status = nf_get_var_double(incID,ilevID,xlevel)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)							

        STATUS = NF_INQ_DIMID(incID, 'lat', LATID)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
        ! get lat length
        STATUS = NF_INQ_DIMLEN(incID, LATID, LATLEN)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
        
        STATUS = NF_INQ_DIMID(incID, 'lon', LONID)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
        ! get lat length
        STATUS = NF_INQ_DIMLEN(incID, LONID, LONLEN)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)

        STATUS = NF_INQ_DIMID(incID, 'level', LEVELID)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
        ! get lat length
        STATUS = NF_INQ_DIMLEN(incID, LEVELID, LEVELLEN)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
      
        STATUS = NF_INQ_DIMID(incID, 'time', ITIID)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
        ! get lat length
        STATUS = NF_INQ_DIMLEN(incID, ITIID, ITILEN)
        IF (STATUS .NE. NF_NOERR) CALL HANDLE_ERR(STATUS)
        
        status = nf_close(incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)		      

        print*,LATLEN,LONLEN,LEVELLEN,ITILEN


        
        if (LATLEN.ne.ydim) then
        print*,'--------------------------------------------' 	   	   	   
        print*,'!!! STOP - the number of gaussian latitudes in input file does not 
     &  correspond to ydim and 2*JG !!! '
        print*,'Check this before running again please.'
        goto 1001
        end if
        if (LONLEN.ne.xdim) then
        print*,'--------------------------------------------' 	   	   	   
        print*,'!!! STOP - the number of longitudes in input file does not correspond 
     &  to xdim and MG !!! '
        print*,'Check this before running again please.'
        goto 1001
        end if
         if (LEVELLEN.ne.kdim) then
        print*,'--------------------------------------------' 	   	   	   
        print*,'!!! STOP - the number of levels in input file does not correspond to 
     &  kdim and nl1 !!! '
        print*,'Check this before running again please.'
        goto 1001
        end if       
             
        
        if (xlevel(1).gt.xlevel(2)) then
        DO L=1,kdim
        print*,xlevel(L)
        ENDDO
        print*,'--------------------------------------------' 	   	   	   
         print*,'!!! STOP - vlevels must be ordered from top to surface'
         print*,'you should run nc2model again'         
        goto 1001
        end if
       
       if (xlat(1).lt.xlat(2)) then
       DO L=1,ydim
       print*,xlat(L)
       ENDDO
        print*,'--------------------------------------------' 	   	   	   
        print*,'!!! STOP - Data must be ordered from North to South!!!'
             print*,'you should run nc2model again'     
       goto 1001
       end if
c =========================================================
        
        Ntotrec = ITILEN  ! was  read from input file
c LOOP on individual time records
        print*,'reading individual records from  nc files...'
      do 1000 iitt=1,Ntotrec       ! reads 1 record at a time
      print*,'----RECORD --------------------------------------'  
      print*,iitt
       start(1)=1
       start(2)=1
       start(3)=1
       start(4)=iitt
       
       count(1)=xdim
       count(2)=ydim
       count(3)=kdim
       count(4)=1
       
c-----------------------------------------------------------
c Reading file fichinUWND:

c        print*,'-------------test-open-------------------------'
        status = nf_open(fichinUWND,NF_NOWRITE,incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
		 
c	    print*,'-------------test-inq------------------'
        status = nf_inq_varid(incID,'u',iuID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
        
c        print*,'-------------test-get------------------'       
        status = nf_get_vara_double(incID,iuID,start,count,xu)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
	
        status = nf_close(incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)		      
c        print*,'-------------test-close----------------'


c-----------------------------------------------------------
c Reading file fichinVWND:

c        print*,'-------------test-open-----------------'
        status = nf_open(fichinVWND,NF_NOWRITE,incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
		 
c	    print*,'-------------test-inq------------------'
        status = nf_inq_varid(incID,'v',ivID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
      
c        print*,'-------------test-get------------------'        
        status = nf_get_vara_double(incID,ivID,start,count,xv)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)						

        status = nf_close(incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
c     	print*,'-------------test-close----------------'

c-----------------------------------------------------------
c Reading file fichinAIR:

c        print*,'-------------test-open-----------------'
        status = nf_open(fichinAIR,NF_NOWRITE,incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
		 
c	    print*,'-------------test-inq------------------'
        status = nf_inq_varid(incID,'air',iairID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
      
c        print*,'-------------test-get------------------'        
        status = nf_get_vara_double(incID,iairID,start,count,xair)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)					

        status = nf_close(incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
c    	print*,'-------------test-close----------------'

c ---------------------------------------------------------- 
c Reading file fichinght:

c       print*,'-------------test-open-----------------'
        status = nf_open(fichinGHT,NF_NOWRITE,incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
		 
c    	print*,'-------------test-inq------------------'
        status = nf_inq_varid(incID,'ght',ightID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
      
c        print*,'-------------test-get------------------'
        
        status = nf_get_vara_double(incID,ightID,start,count,xght)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)					

        status = nf_close(incID)
        IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
c        print*,'-------------test-close----------------'
        
 
c ---------------------------------------------------------- 
c Reading file fichinQ:

c        print*,'-------------test-open-----------------'
         status = nf_open(fichinQ,NF_NOWRITE,incID)
         IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)

c        print*,'-------------test-inq------------------'
         status = nf_inq_varid(incID,'q',iqID)
         IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
       
c        print*,'-------------test-get------------------'
         
         status = nf_get_vara_double(incID,iqID,start,count,xq)
         IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)					

         status = nf_close(incID)
         IF (status .NE. NF_NOERR)  CALL HANDLE_ERR(status)
c        print*,'-------------test-close----------------'
        


Cc ----------------------------------------------------------
Cc Loop on time to compute SP log surface pressure from barometric equation	

	  do tp=1,tmp1
	   do i=1,mg
	   do j=1,jg2
	   SP(i,j,tp)=(xght(i,j,kdim,tp)*GA)/(GASCON*xair(i,j,kdim,tp))    ! kdim must be the coordinate index corresponding to pressure level 1000 hPa
	   enddo
	   enddo
	  enddo
CC Note: At that point, SP  actually equals  SP = ln(Po/P1000) where Po is the surface pressure and P1000 = 1000 hPa
CC so the actual surface pressure would be Po = 1000*exp(SP)
       print*,'surf pressure... ', 1000*exp(SP(10,10,1))



c ---------------------------------------------------------- 
c Calling suboutine interpv...
c Verticaly interpolation onto 10 sigma levels
c for the model
c Input variables xu,xv,xair must have their pressure levels 
c in increasing order. Ex: 50,100,250,500,700,850,1000 
   	   	   
	  print*,'Calling suboutine interpv for u,v,air...'
	  call vintp(xu,Gsigu,xlevel,SP)
	  call vintp(xv,Gsigv,xlevel,SP)
	  call vintp(xair,Gsigair,xlevel,SP)
	  call vintp(xq,Gsigq,xlevel,SP)

c          print*,Gsigu(30,30,9,1)
c          print*,Gsigv(30,30,9,1)
c          print*,Gsigair(30,30,9,1)

c ----------------------------------------------------------
c Writing output on the 10 sigmas levels (fort.33)... 
c        
          
	  print*,'Writing output rec... ',iitt 
c Writing variables in double precision
	  do tp=1,tmp1
	  do i=1,mg
	  do j=1,jg2
         WDPSP(i,j)=SP(i,j,tp)
	     do k=1,nl2
              WuDP(i,j,k)=Gsigu(i,j,k,tp)
              WvDP(i,j,k)=Gsigv(i,j,k,tp)
              WairDP(i,j,k)=Gsigair(i,j,k,tp)
              WqDP(i,j,k)=Gsigq(i,j,k,tp)
	    enddo
	  enddo              
	  enddo
	  enddo	  

C     write(13)iitt,WuDP,WvDP,WairDP,WDPSP,iitt
      write(13)iitt,WuDP,WvDP,WairDP,WDPSP,WqDP,iitt   ! with q. Modify specan too!
      print*,"check out u,v,air:"
      print*,WuDP(30,30,9),WvDP(30,30,9),WairDP(30,30,9)            
      print*,"check out... q",WqDP(30,30,9)

 1000 CONTINUE
 1001 CONTINUE
      END


c END OF MAIN PROGRAM	 
c ---------------------------------------------------------- 
c ---------------------------------------------------------- 
c ---------------------------------------------------------- 
c ---------------------------------------------------------- 


      SUBROUTINE VINTP(X1,X2,PS,SP)
c Vertical interpolation on the 10 sigma levels of the model
      integer mg,jg2,nl1,nl2,tmp1,I,J,K,KK,L,tp
      PARAMETER (mg=128,jg2=64,nl1=17,nl2=15,tmp1=1)
      REAL X1,X2,PS(nl1),DSIGMA,PVAL,X3
      REAL SP(mg,jg2,tmp1),SIGMA2(nl2),SIGMAH(nl2-1)
      dimension X1(mg,jg2,nl1,tmp1),X2(mg,jg2,nl2,tmp1)
      dimension X3(mg,jg2,nl1,tmp1)


C***** new specification for custom 15 level model

      DATA SIGMA2/0.0375,0.1,0.15,0.2,0.25,0.3125,0.4,0.5,0.6,0.7,
     *     0.7916667,0.85,0.8833333,0.925,0.975/
      
      
C*****CODE FOR EQUALLY SPACED LEVELS
 
C     DSIGMA=1./REAL(nl2)
c      print*,nl2
C     SIGMA2(1)=DSIGMA/2.
c      print*,SIGMA2(1)
C     DO 5 L=2,nl2
C     SIGMA2(L)=SIGMA2(1)+DSIGMA*(L-1) !SIGMA2(L-1)+DSIGMA
C5    CONTINUE


C***OLD -- CODE FROM MODEL TO SET LEVEL SPACING*********
C
C     PI2=6.283185307
C     P=0.0
C     T1=(.9375/.94-1.25)/(.9375*(SQRT(.9375)-1.0))
C     T2=4.0+T1

C     DO 25 L=1,nl2-1
C     P=P+1./REAL(nl2)
C     SIGMAH(L)=P*(2.0-P)*(1.0+0.25*SIN(PI2*(P**.6)))/
C    &(5.0-T2*P+T1*(P**1.5))
C25   CONTINUE
C
C     S1=0.
C     DO 60 L=1,nl2-1
C     S2=SIGMAH(L)
C     SIGMA2(L)=0.5*(S2+S1)
C  60 S1=S2
C     SIGMA2(nl2)=0.5*(1.+SIGMAH(nl2-1))
C
C*********************************************************

      DO 1000 tp=1,tmp1
      DO 1000 J=1,jg2
      DO 1000 I=1,mg

      DO 30 K=1,nl2

C steph - at that point, SP  actually equals  SP = ln(Po/P1000) where Po is the surface pressure and P1000 = 1000 hPa
C So the actual surface pressure is  Po = 1000 * exp(SP)
C See just below where PVAL is the pressure at one sigma level and PVAL = sigma * Po = sigma * 1000 * exp(SP) 

      PVAL=SIGMA2(K)*1000.*EXP(SP(I,J,tp))
C     print*,'PVAL ',K,PVAL,SIGMA2(K)
C*****if above highest level do linear extrapolation
      IF (PVAL.LT.PS(1)) THEN
         X2(I,J,K,tp)=X1(I,J,1,tp) +(X1(I,J,1,tp)-X1(I,J,2,tp))*
     & ((PS(1)-PVAL)/(PS(2)-PS(1)))
C*****if below lowest level do linear extrapolation
      ELSE IF (PVAL.GE.PS(nl1)) THEN
         X2(I,J,K,tp)=X1(I,J,nl1,tp) +(X1(I,J,nl1,tp)-X1(I,J,nl1-1,tp))*
     &   ((PS(nl1)-PVAL)/(PS(nl1-1)-PS(nl1)))
C*****otherwise just do linear interpolation - moving up from the 
C     bottom until you're in the right layer
      ELSE
         DO 40 KK=nl1,2,-1
         IF (PVAL.LT.PS(KK)) THEN
           X2(I,J,K,tp)=X1(I,J,KK-1,tp)+(X1(I,J,KK,tp)-X1(I,J,KK-1,tp))*
     &      ((PVAL-PS(KK-1))/(PS(KK)-PS(KK-1)))
         END IF
 40      CONTINUE
      END IF

 30   CONTINUE

 1000 CONTINUE

      RETURN
      END



C ###################################################################################################
C     HANDLE_ERR
C ###################################################################################################
      SUBROUTINE HANDLE_ERR(info)
c     Handles NETCDF errors
      implicit none
      include 'netcdf.inc'
      integer info
      IF (info .NE. NF_NOERR) THEN
       PRINT *, NF_STRERROR(info)
       STOP 'Sorry, program stopped. Check the NETCDF error above.'
      ENDIF
      END

