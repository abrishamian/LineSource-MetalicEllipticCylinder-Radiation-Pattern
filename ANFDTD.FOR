	PROGRAM FDTD2D_CYL
	IMPLICIT NONE
	INTEGER MAX,MPML
	PARAMETER(MAX=450,MPML=20)

	INTEGER NX,NY,NPML,NSTEP,IC,JC,NPX,NPY,I,J,M,K,N
      INTEGER MEDIA(MAX,MAX)
	REAL*8 Ez(MAX,MAX),Ezx(MAX,MAX),Ezy(MAX,MAX)
	REAL*8 Hx(MAX,MAX),Hy(MAX,MAX),X(4*MAX),Y(4*MAX)

	REAL*8 CAEzx(20), CBEzx(20)
	REAL*8 CAEzy(20), CBEzy(20)
	REAL*8 DAHx(20) , DBHx(20)
	REAL*8 DAHy(20) , DBHy(20)
	 
	REAL*8 C1(MPML),C2(MPML)

	REAL*8 SIGX(MPML),SIGMX(MPML),SIDE
	REAL*8 SIGY(MPML),SIGMY(MPML),PHI

	REAL*8 PI,E0,U0,C0,ETA,F0,LAMBDA,BETA,A1,B1
	REAL*8 SIGMAX,SIGMMAX,DL,DT,R0,T,T0,WIDTH,R,A,B

	INTEGER NV(2,4*MAX),NS,Ihmin,Ihmax,Jhmin,Jhmax
	INTEGER NP,NC,L

	COMPLEX*16 Ezf_low(MAX) , Ezf_up(MAX)   ,
     &           Ezf_left(MAX), Ezf_right(MAX),
     &           Hxf_low(MAX) , Hxf_up(MAX)   ,
     &           Hyf_left(MAX), Hyf_right(MAX),
     &           Js_low(MAX)  , Js_up(MAX)    ,
     &           Js_right(MAX), Js_left(MAX)  ,
     &           Ms_low(MAX)  , Ms_up(MAX)	,
     &           Ms_left(MAX) , Ms_right(MAX) ,
     &           JSZ(4*MAX)   , MSX(4*MAX)    , MSY(4*MAX) 
              
      COMPLEX*16 CJ,ARG,EZT

	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,F0,CJ
C---------------------------------------------------------------------
	print*,'                                                   '
      print*,'     ษออออออออออออออออออออออออออออออออออออออออออป  '
      print*,'     บ            IN THE NAME OF GOD            บ  '
      print*,'     บ             M.S.AbrIshamIan              บ  '
      print*,'     บ   K.N. ToosI UnIversIty of Technology    บ  '
      print*,'     บ               Tehran - Iran              บ  '
      print*,'     บ             P.O.Box 16315-1355           บ  '
      print*,'     บ      EmaIl, msabrIsh@eetD.Kntu.ac.Ir     บ  '
      print*,'     ศออออออออออออออออออออออออออออออออออออออออออผ  '
	print*,'                                                   '
C---------------------------------------------------------------------	 
      NSTEP = 2000				   ! TOTAL NUMBER OF TIME STEPS
      Nx = 400					   ! TOTAL SPECIAL STEPS (X AXIS)
      Ny = 400 	    			   ! TOTAL SPECIAL STEPS (Y AXIS)
      NPML = 10                       ! PML Cells

      NPX = Nx - NPML
      NPY = Ny - NPML
  	NS = 80					       !  NUMBER OF CELLS IN ONE RADIUS

      IC = Nx/2			    	   ! ( antenna )SOURCE LOCATION
      JC = Ny/2 + NS


	Jhmin = NPML + 2				 ! HUYGENCE SURFACE 
	Jhmax = NY-(NPML + 2)

	Ihmin = NPML + 2
	Ihmax = Nx-(NPML + 2)	
C!***********************************************************
C!*                       Constants                         *
C!***********************************************************
      CJ = (0.D0,1.D0)
	PI = 4.0 * DATAN(1.D0)         !  ใ = 3.1415
	C0 = 2.997925E8                !  SPEED OF LIGHT
	E0 = 8.854223E-12              !  ๎0=PERMITTIVITY OF FREE SPACE
	U0 = 1.256640E-6               !  ๆ0 =PERMEABLITY OF FEEE SPACE
	ETA = SQRT(U0/E0)              !  FREE SPACE IMPEDANCE = 377๊
C!***********************************************************
C!*                       FDTD Constants                    *
C!***********************************************************
      F0 = 1.E9                !  FREQUENCY
	LAMBDA = C0/F0           ! 	WAVELENGTH
	BETA = 2*PI/LAMBDA       !  WAVE NUMBER

      A = LAMBDA/4             !  HALF OF LONG DIAMETER
	B = A/2					 !  HALF OF SHORT DIAMETER
      DL = A/NS                !  SPACE INCREMENT
      DT = DL/C0/2			 !  TIME INCREMENT
      ARG = -CJ*2*PI*F0*DT     !  Frequency Domain Data
C!***********************************************************
C!*                      Guassian  Pulse                    *
C!***********************************************************
      T0 = 0
      WIDTH = 8
      T = 0
C***********************************************************************
C*                           Field Initialization                      *
C***********************************************************************
      DO I = 1 , NX
	 DO J = 1 , NY
        Hx(I,J) = 0.D0
        Hy(I,J) = 0.D0
	 ENDDO
	ENDDO

      DO I = 1 , NX
	 DO J = 1 , NY
        Ezx(I,J) = 0.D0
        Ezy(I,J) = 0.D0
        Ez(I,J) = 0.D0
	 ENDDO
	ENDDO
C***********************************************************************        
C*                     ... Frequency Domain Data  ...					 *
C***********************************************************************
      DO I = 1 , MAX          
	 Ezf_low(I) = (0.D0,0.D0)
       Ezf_up(I) = (0.D0,0.D0)
       Hxf_low(I) = (0.D0,0.D0)
       Hxf_up(I) = (0.D0,0.D0)
       Js_low(I) = (0.D0,0.D0)
       Js_up(I) = (0.D0,0.D0)
       Ms_low(I) = (0.D0,0.D0)
       Ms_up(I) = (0.D0,0.D0)

       Ezf_left(I) = (0.D0,0.D0) 
       Ezf_right(I) = (0.D0,0.D0)
       Hyf_left(I) = (0.D0,0.D0)
       Hyf_right(I) = (0.D0,0.D0)
       Js_right(I) = (0.D0,0.D0) 
       Js_left(I) = (0.D0,0.D0)  
       Ms_left(I) = (0.D0,0.D0)
       Ms_right(I) = (0.D0,0.D0)        
	ENDDO
	DO I = 1 , 4*MAX
	 JSZ(I) = (0.D0,0.D0)
	 MSX(I) = (0.D0,0.D0)
	 MSY(I) = (0.D0,0.D0)
	ENDDO
C***********************************************************************
C               Coefficient Initialization                             *
C***********************************************************************
      DO I = 1 , 20
       CaEzx(I) = 1.D0
       CbEzx(I) = DT/E0/DL
       CaEzy(I) = 1.D0
       CbEzy(I) = DT/E0/DL

       Dahx(I) = 1.D0
       Dbhx(I) = DT/U0/DL
       Dahy(I) = 1.D0
       Dbhy(I) = DT/U0/DL
	ENDDO
C*************************************************************
C*                   Cylinder Definition                     *
C************************************************************* 
      DO I = 1 , NX
       DO J = 1 , NY
	  A1 = DL*(I-Nx/2)
	  B1 = DL*(J-Ny/2)
	  R = (A1/A)**2 + (B1/B)**2
        IF(R.LE.1.D0)THEN
	   MEDIA(I,J) = 15
	  ELSE
	   MEDIA(I,J) = 14
        ENDIF
       ENDDO
      ENDDO
C----------------------------<< PML CODE 	>>-----------------------
	DO L = 1 , NPML
	 DO I = L , NX+1-L
	  DO J = L , NY+1-L
	   IF(I.EQ.L.OR.J.EQ.L.OR.I.EQ.NX+1-L.OR.J.EQ.NY+1-L)THEN
	    MEDIA(I,J) = L	
	   ENDIF	   
	  ENDDO
	 ENDDO
	ENDDO

      CaEzx(15) = -1.0
      CaEzy(15) = -1.0			  ! CONDUCTOR
      CbEzx(15) = 0.0
      CbEzy(15) = 0.0      
C--------------------------<< PML >>--------------------------
      M = 3
	R0 = EXP(-16.)
      SIGMAX = -DLOG(R0)*(M + 1.D0)/(2*ETA*NPML*DL)
      SIGMMAX = SIGMAX*ETA**2
      
	DO I = 1 , NPML 
       SIGX(I) = SIGMAX*((I-0.5D0)/NPML)**M
       SIGY(I) = SIGMAX*((I-0.5D0)/NPML)**M
      ENDDO

      DO I = 1 , NPML    
       SIGMX(I) = SIGMMAX*(REAL(I)/NPML)**M
       SIGMY(I) = SIGMMAX*(REAL(I)/NPML)**M
      ENDDO
C*************************************************************
C                         Ezx PML                            *
C*************************************************************
      DO I = 1, NPML
       C1(I) = (1.D0 - SIGX(I)*DT/2/E0)/(1.D0 + SIGX(I)*DT/2/E0)
       C2(I) = DT/E0/DL/(1.D0 + SIGX(I)*DT/2/E0)
      ENDDO  
      DO J = 1 , NY
       DO I = 1 , NPML                 
        K = NPML + 1 - I
        CaEzx(MEDIA(I,J)) = C1(K)
        CbEzx(MEDIA(I,J)) = C2(K)	
       ENDDO
       DO I = NPX , NX
        K = I - NPX + 1
        CaEzx(MEDIA(I,J)) = C1(K)
        CbEzx(MEDIA(I,J)) = C2(K)     
       ENDDO
      ENDDO
C*************************************************************
C*                         Ezy                               *
C*************************************************************
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGY(I)*DT/2/E0)/(1.D0 + SIGY(I)*DT/2/E0)
       C2(I) = DT/E0/DL/(1.D0 + SIGY(I)*DT/2/E0)    ! OK
      ENDDO
	  
      DO I = 1 , NX
       DO J = 1 , NPML 
        K = NPML + 1 - J
        CaEzy(MEDIA(I,J)) = C1(K)
        CbEzy(MEDIA(I,J)) = C2(K)
       ENDDO               
       DO J = NPY  , NY
        K = J - NPY + 1
        CaEzy(MEDIA(I,J)) = C1(K)
        CbEzy(MEDIA(I,J)) = C2(K)
       ENDDO
      ENDDO
C************************************************************
C                        Hx                                 *
C************************************************************
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGMY(I)*DT/2/U0)/(1.D0 + SIGMY(I)*DT/2/U0)
       C2(I) = DT/U0/DL/(1.D0 + SIGMY(I)*DT/2/U0)
	ENDDO
      DO  I = 1 , NX
       DO J = 1 , NPML
        K = NPML + 1 - J
        Dahx(MEDIA(I,J)) = C1(K)
        Dbhx(MEDIA(I,J)) = C2(K)
       ENDDO
       DO J = NPY , NY
        K = J - NPY + 1
        Dahx(MEDIA(I,J)) = C1(K)
        Dbhx(MEDIA(I,J)) = C2(K)		   
       ENDDO
      ENDDO
C************************************************************
C                        Hy                                *
C************************************************************
      DO I = 1 , NPML
       C1(I) = (1.D0 - SIGMX(I)*DT/2/U0)/(1.D0 + SIGMX(I)*DT/2/U0)
       C2(I) = DT/U0/DL/(1.D0 + SIGMX(I)*DT/2/U0)   
	ENDDO

      DO J =  1 , NY
       DO I = 1 , NPML
        K = NPML + 1 - I
        Dahy(MEDIA(I,J)) = C1(K)
        Dbhy(MEDIA(I,J)) = C2(K)
       ENDDO
       DO I = NPX  , NX
        K = I - NPX + 1
        Dahy(MEDIA(I,J)) = C1(K)
        Dbhy(MEDIA(I,J)) = C2(K)
       ENDDO
      ENDDO                      
C!********************************************************
C!*                   Main  Time Loop                    *
C!********************************************************
      DO N = 1 , NSTEP

	 PRINT*,N
       T = REAL(N)   
C!*****************************************************
C!*                        Ezx                        *
C!*****************************************************
       DO I = 2 , Nx
	  DO J = 2 , Ny
         Ezx(I,J) = CAEzx(MEDIA(I,J))*Ezx(I,J) + CBEzx(MEDIA(I,J))*
     &              ( Hy(I,J) - Hy(I-1,J) )
	  ENDDO
	 ENDDO
C!*****************************************************
C!*                        Ezy                        *
C!*****************************************************
       DO I = 2 , Nx
	  DO J = 2 , Ny
         Ezy(I,J) = CAEzy(MEDIA(I,J))*Ezy(I,J) - CBEzy(MEDIA(I,J))*
     &             ( Hx(I,J) - Hx(I,J-1) )
	  ENDDO
	 ENDDO
C!*****************************************************
C!*                        Ez                         *
C!*****************************************************
       DO I = 1 , Nx
	  DO J = 1  , Ny
	   A1 = DL*(I-Nx/2)
	   B1 = DL*(J-Ny/2)
	   R = (A1/A)**2+ (B1/B)**2
         IF(R.LE.1.D0)THEN		! CONDUCTING CYLINDER
          Ezx(I,J) = 0.D0
	    Ezy(I,J) = 0.D0
         ELSE
          Ez(I,J) = Ezx(I,J) + Ezy(I,J)
	   ENDIF
	  ENDDO
	 ENDDO   
C!******************************************************
C!*                       Excitaion                    *
C!******************************************************
       Ez(IC,JC) = + 1000*DEXP(-.5D0*((T-T0)/WIDTH)**2)   
C!*****************************************************
C!*                        Hx                         *
C!*****************************************************
       DO I = 1 , Nx
	  DO J = 1  , Ny
         Hx(I,J) = DAHx(MEDIA(I,J))*Hx(I,J) - DBHx(MEDIA(I,J))*
     &             ( Ez(I,J+1) - Ez(I,J))
	  ENDDO
	 ENDDO  
C!*****************************************************
C!*                        Hy                         *
C!*****************************************************
       DO I = 1 , Nx
	  DO J = 1  , Ny
         Hy(I,J) = DAHy(MEDIA(I,J))*Hy(I,J) + DBHy(MEDIA(I,J))*
     &             ( Ez(I+1,J) - Ez(I,J) )
	  ENDDO
	 ENDDO         
C*******************************************************************
C*                     Fourier Transformation   Ez                 *
C*******************************************************************
       DO I = Ihmin , Ihmax       
        Ezf_low(I) = Ezf_low(I) + Ez(I,Jhmin)*CDEXP(ARG*N)
       ENDDO

       DO I = Ihmin , Ihmax
        K = Ihmax + Ihmin - I           
        Ezf_up(I) = Ezf_up(I) + Ez(K,Jhmax)*CDEXP(ARG*N)    
       ENDDO
 
       DO J = Jhmin , Jhmax
        K = Jhmax + Jhmin - J                    
        Ezf_left(J) = Ezf_left(J) + Ez(Ihmin,K)*CDEXP(ARG*N)
       ENDDO
       
       DO J = Jhmin , Jhmax
        Ezf_right(J) = Ezf_right(J) + Ez(Ihmax,J)*CDEXP(ARG*N)
       ENDDO       
C*****************************************************************
C*                      Fourier Transformation    Hx & Hy        *       
C*****************************************************************
       DO I = Ihmin , Ihmax
        Hxf_low(I) = Hxf_low(I) + Hx(I,Jhmin)*CDEXP(ARG*N)
       ENDDO
       
       DO I = Ihmin , Ihmax
        K = Ihmax + Ihmin - I                     
        Hxf_up(I) = Hxf_up(I) + Hx(K,Jhmax)*CDEXP(ARG*N)
       ENDDO
           
       DO J = Jhmin , Jhmax
        K = Jhmax + Jhmin - J            
        Hyf_left(J) = Hyf_left(J) + Hy(Ihmin,K)*CDEXP(ARG*N)
       ENDDO
                
       DO J = Jhmin , Jhmax
        Hyf_right(J) = Hyf_right(J) + Hy(Ihmax,J)*CDEXP(ARG*N)
       ENDDO

      ENDDO  ! <<< ... End of Time Loop ... >>>
C--------------<< NEAR SCATTERING FIELD AND EQUIVALENT CURRENT >>---------
C*****************************************************************
C                         Js  & Ms                               *
C*****************************************************************
      DO I = Ihmin , Ihmax
       Js_low(I) = Hxf_low(I)
       Js_up(I) = -Hxf_up(I)	  
       Ms_low(I) = Ezf_low(I)
       Ms_up(I) = -Ezf_up(I) 	  
	ENDDO

	DO J = Jhmin , Jhmax
       Js_right(J) = Hyf_right(J)    
       Js_left(J) =  -Hyf_left(J)               
       Ms_right(J) = Ezf_right(J)   
       Ms_left(J) = -Ezf_left(J)	 
	ENDDO

	N = Ihmax-Ihmin+1
	K = 1
	DO I = Ihmin , Ihmax	  	  
	 JSZ(K) = Js_low(I)	  
	 JSZ(K+N) = Js_right(I)
	 JSZ(K+2*N) = Js_up(I)
	 JSZ(K+3*N) = Js_left(I)
	 K = K + 1
	ENDDO

	K = 1
	DO I = Ihmin , Ihmax
	 MSX(K) = Ms_low(I)	  
	 MSX(K+N) = (0.D0,0.D0)
	 MSX(K+2*N) = Ms_up(I)
	 MSX(K+3*N) = (0.D0,0.D0)
	 K = K + 1
	ENDDO

	K = 1
	DO I = Ihmin , Ihmax
	 MSY(K) = (0.D0,0.D0)	  
	 MSY(K+N) = Ms_right(I)
	 MSY(K+2*N) = (0.D0,0.D0)
	 MSY(K+3*N) = Ms_left(I)
	 K = K + 1
	ENDDO
C*****************************************************************
C*                        Post Processing                        *
C*****************************************************************
C--------------------------<< FAR FIELD CALCULATION  >>-------------
      OPEN(3,FILE='S3.P')
	N = (Ihmax-Ihmin) + 1

      SIDE = N*DL     			   !  THE SIDE OF SQUARE	
      CALL SQUARE(SIDE,N,X,Y,NP,NC,NV)
	PRINT*,'  NUMBER OF POINTS=',NP
	PRINT*,'  NUMBER OF CELLS =',NC
	R = 5*LAMBDA

	DO I = 0 , 360 , 5  
	 PHI = REAL(I)*PI/180
	 CALL FARFIELD(R,PHI,NC,NV,X,Y,JSZ,MSX,MSY,EZT)

	 WRITE(*,25) REAL(I)*PI/180 , 20*LOG10(ABS(EZT))
	 WRITE(3,25) REAL(I)*PI/180 , 20*LOG10(ABS(EZT))
	ENDDO
      CLOSE(3)

 25   FORMAT(3X,F15.6,3X,F15.6)

	STOP
	END
C************************************************************************	  
      SUBROUTINE FARFIELD(R,PHI,NC,NV,X,Y,JSZ,MSX,MSY,EZ)
	IMPLICIT NONE
	INTEGER NC,NV(2,*)
	REAL*8 R,PHI,X(*),Y(*),PI,BETA,LAMBDA,ETA,U0,FR,W
	COMPLEX*16 PSI,FX,FY,EZ,JC,JSZ(*),MSX(*),MSY(*)
	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,FR,JC
	W = 2*PI*FR
	CALL PSIZ(JSZ,X,Y,NC,NV,R,PHI,PSI)
	CALL FXYEQ(MSX,X,Y,NC,NV,R,PHI,FX)
	CALL FXYEQ(MSY,X,Y,NC,NV,R,PHI,FY)
	EZ	= -JC*W*U0*PSI + JC*BETA*(-FX*DSIN(PHI)+FY*DCOS(PHI))  
	RETURN
	END
C***********************************************************************	 
      SUBROUTINE PSIZ(JSZ,X,Y,NC,NV,R,PHI,PSI)
	IMPLICIT NONE
	INTEGER I,NC,NV(2,*)
	REAL*8 PI,BETA,LAMBDA,ETA,U0,FR,X(*),Y(*),R,PHI,DL,XC,YC
	COMPLEX*16 JC,PSI,KC,SUM,JSZ(*) 
	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,FR,JC
      KC = CDEXP(-JC*(BETA*R+3*PI/4))/DSQRT(8*PI*BETA*R)
	SUM = (0.0,0.0)
	DO I = 1 , NC
	 DL = DSQRT(( X(NV(2,I)) - X(NV(1,I)) )**2 +
     &            ( Y(NV(2,I)) - Y(NV(1,I)) )**2 )
	 XC = ( X(NV(1,I)) + X(NV(2,I)) )/2
	 YC = ( Y(NV(1,I)) + Y(NV(2,I)) )/2
	 SUM = SUM + JSZ(I)*CDEXP(JC*BETA*(XC*DCOS(PHI)+YC*DSIN(PHI)))*DL
	ENDDO
	PSI = SUM*KC
	RETURN
	END
C***********************************************************************
      SUBROUTINE FXYEQ(MSXY,X,Y,NC,NV,R,PHI,RES)
	IMPLICIT NONE
	INTEGER I,NC,NV(2,*)
	REAL*8 PI,BETA,LAMBDA,ETA,U0,FR,X(*),Y(*),R,PHI,DL,XC,YC
	COMPLEX*16 JC,RES,KC,SUM,MSXY(*) 
	COMMON/CONSTANT/PI,BETA,LAMBDA,ETA,U0,FR,JC
      KC = CDEXP(-JC*(BETA*R+3*PI/4))/SQRT(8*PI*BETA*R)
	SUM = (0.0,0.0)
	DO I = 1 , NC
	 DL = DSQRT(( X(NV(2,I)) - X(NV(1,I)) )**2 +
     &            ( Y(NV(2,I)) - Y(NV(1,I)) )**2 )
	 XC = ( X(NV(1,I)) + X(NV(2,I)) )/2
	 YC = ( Y(NV(1,I)) + Y(NV(2,I)) )/2
	 SUM = SUM + MSXY(I)*CDEXP(JC*BETA*(XC*DCOS(PHI)+YC*DSIN(PHI)))*DL
	ENDDO
	RES = SUM*KC
	RETURN
	END
C***********************************************************************
	SUBROUTINE RTOP(X,Y,R,PHI)
	IMPLICIT NONE
	REAL*8 R,PHI,X,Y
	R = DSQRT(X*X + Y*Y )
	PHI = DATAN2(Y,X)
	RETURN
	END
C***********************************************************************
	SUBROUTINE TESTP(X,Y,A,B,ID,K,NP)
	IMPLICIT NONE
	REAL*8 X(*),Y(*),A,B,A1,B1,R
	INTEGER K,NP,ID
	DO K = 1 , NP
	 A1 = DABS(A - X(K))
	 B1 = DABS(B - Y(K))
	 R = DSQRT( A1*A1 + B1*B1  )
	 IF(R.LT.1.D-6)THEN
	  ID = 0
	  GOTO 100
	 ENDIF
	ENDDO
	ID = 1
	NP = NP + 1
	X(NP) = A
	Y(NP) = B
 100  CONTINUE
	RETURN
	END
C***********************************************************************
	SUBROUTINE SQUARE(SIDE,N,X,Y,NP,NC,NV)
	IMPLICIT NONE
	REAL*8 SIDE,X(*),Y(*),A,B,D
	INTEGER NP,NC,NV(2,*),ID,I,N,J,K
	D = SIDE/N
	NC = 0
	DO J = 1 , 4
	 DO I = 1 , N
	  IF(J.EQ.1)THEN
	   NC = NC + 1
	   A = -SIDE/2+(I-1)*D  
	   B = -SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = -SIDE/2 + I*D  
	   B = -SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
	  ELSEIF(J.EQ.2)THEN
	   NC = NC + 1
	   A = SIDE/2
	   B = -SIDE/2 + (I-1)*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = SIDE/2   
	   B = -SIDE/2 + I*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
	  ELSEIF(J.EQ.3)THEN
	   NC = NC + 1
	   A =-SIDE/2+N*D-(I-1)*D
	   B = SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = -SIDE/2 + N*D - I*D   
	   B = SIDE/2 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
	  ELSEIF(J.EQ.4)THEN
	   NC = NC + 1
	   A = -SIDE/2
	   B = -SIDE/2 + N*D-(I-1)*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(1,NC) = K
	   ELSE
	    NV(1,NC) = NP
	   ENDIF
	   A = -SIDE/2   
	   B = -SIDE/2 + N*D - I*D 
	   CALL TESTP(X,Y,A,B,ID,K,NP)
	   IF(ID.EQ.0)THEN
	    NV(2,NC) = K
	   ELSE
	    NV(2,NC) = NP
	   ENDIF
        ENDIF  
	 ENDDO
	ENDDO
	RETURN
	END
C***********************************************************************
