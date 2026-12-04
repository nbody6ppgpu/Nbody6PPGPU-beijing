      SUBROUTINE MYDUMP(II,JUNIT)
*
*
*       COMMON save or read.
*       --------------------
*       II = 0 for read, 1 for write
*       JUNIT = unit number, usually 1 or 2 (comm.1 or comm.2)
*
      IMPLICIT REAL*8  (A-H,O-Z)
      INCLUDE 'params.h'
      INCLUDE 'timing.h'
      INCLUDE 'mpi_base.h'
      INCLUDE 'tlist.h'
#ifdef TT
      INCLUDE 'tt.h'
#endif
      PARAMETER  (NA=85,NB=168,NC=530,ND=381+MLR+MLD+MLV,NE=24,NM=60,
     &    NG=132,NL=99,NO=20*MCL+16,NP=32*NTMAX,NQ=31*MMAX,
     &    NS=44*MMAX)
      REAL*4  B,C,D,E,G,L,M,O,P,Q,S
      INTEGER K,I,NPARTMP(10),KSTAR,NCOMM,IA,JJ
      REAL*8 Mdisc
*
#ifdef PARALLEL
      integer iinl,iisize,inl,istart,iend,ilen,irun,idiff,jsize
      integer inum(maxpe),ista(maxpe)
      data iisize/4/
#endif
      COMMON/NAMES/  NTOT,NPAIRS,NTTOT,IA(NA)
      COMMON/COUNTS/ B(NB)
      COMMON/PARAMS/ C(NC)
      COMMON/STARS/  D(ND)
      COMMON/PLPOT/  E(NE)
      COMMON/BLOCKS/ G(NG),KVEC(2*KMAX)
      COMMON/RAND2/  L(NL)
      COMMON/GALAXY/ M(NM)
      COMMON/CLOUDS/ O(NO)
      COMMON/MODES/  P(NP)
      COMMON/RCHE/   Q(NQ)
      COMMON/BINARY/ S(NS)
      COMMON/DRAG/   CMBH,EPS_bh,raccr,qzero,r_crit,Mdisc,hz,EBLCKHL,
     &               E_CORR,a_drag(3,nmax),ediss1,iaccr,idragf,e_ext,
     &               XMR(nmax),RMR(nmax),XINTERMASS(nmax),
     &               XSLOPE(nmax),NParticles,irot_opt,t_diss_on,ROTOUT
*
      COMMON/NBODY/  X(3,NMAX),XDOT(3,NMAX),X0(3,NMAX),X0DOT(3,NMAX),
     &               F(3,NMAX),FDOT(3,NMAX),BODY(NMAX),RS(NMAX),
     &               FI(3,NMAX),D1(3,NMAX),D2(3,NMAX),D3(3,NMAX),
     &               FR(3,NMAX),D1R(3,NMAX),D2R(3,NMAX),D3R(3,NMAX),
     &               STEP(NMAX),T0(NMAX),STEPR(NMAX),T0R(NMAX),
     &               TIMENW(NMAX),RADIUS(NMAX),TEV(NMAX),TEV0(NMAX),
     &               BODY0(NMAX),EPOCH(NMAX),SPIN(NMAX),XSTAR(NMAX),
     &               ZLMSTY(NMAX),FIDOT(3,NMAX),D0(3,NMAX),
     &               FRDOT(3,NMAX),D0R(3,NMAX),KSTAR(NMAX),NAME(NMAX),
     &               IMINR(NMAX),LIST(LMAX,NMAX),ASPN(NMAX)
*
      COMMON/PAIRS/  U(4,KMAX),U0(4,KMAX),UDOT(4,KMAX),FU(4,KMAX),
     &               FUDOT(4,KMAX),FUDOT2(4,KMAX),FUDOT3(4,KMAX),
     &               H(KMAX),HDOT(KMAX),HDOT2(KMAX),HDOT3(KMAX),
     &               HDOT4(KMAX),DTAU(KMAX),TDOT2(KMAX),TDOT3(KMAX),
     &               R(KMAX),R0(KMAX),GAMMA(KMAX),SF(7,KMAX),H0(KMAX),
     &               FP0(4,KMAX),FD0(4,KMAX),KBLIST(10*KMAX),
     &               KSLOW(KMAX),DTGW(KMAX),TBLIST
*
      COMMON/EVEVT/  XMOLDA(NMAX),KWOLDA(NMAX),XMOLDB(NMAX),KWOLDB(NMAX)
*
*     Pulsar: independent dynamic-state common (see include/common6.h
*     and merge-plan.md Sec 7.1); NOT part of COMMON/NBODY, and only
*     indices 1:NSCOUNT are meaningful. Declared here (rather than via
*     INCLUDE 'common6.h', which this routine deliberately avoids) so
*     the layout matches the real declaration exactly.
      INTEGER NAMENS(NMAX),NSTYPE(NMAX),NSSTAT(NMAX),NSCOUNT
      REAL*8 XMNS(NMAX),BMAGNS(NMAX),BMAGNS0(NMAX),XMNS0(NMAX),
     &       PERIODNS(NMAX),AGENSX(NMAX),AGENS0(NMAX),PDOTNS(NMAX)
      COMMON/PSRDAT/ BMAGNS,BMAGNS0,XMNS0,PERIODNS,AGENSX,AGENS0,
     &               PDOTNS,XMNS,NSCOUNT,NSTYPE,NAMENS,NSSTAT
      INTEGER IOPSR
*
*
      REAL*8 CC(265)
      EQUIVALENCE (CC(1),C(1))
*
      CHARACTER*27 FILE(2)
      CHARACTER*20 TCHAR
      CHARACTER*7 FRAG(2)
      DATA FRAG/'comm.1_','comm.2_'/
      DATA J0/0/
      SAVE JJ
*
*       Read or save all COMMON variables (valid for tape or disc).
      IF (II.NE.0) THEN

         if(rank.eq.0) then
*     Save comm.n data in separate files split by time
*     Make sure TTOT is still in CC(158) see common6.h
         TTOT = CC(158)
         DTADJ = CC(3)
         IF(J0.EQ.0)THEN
           JJ = J0
           J0 = 1
         END IF
         JJ = JJ + 1
         NCOMM = IA(16)
         IF(MOD(JJ-1,NCOMM).EQ.0)THEN
         call string_left(TCHAR,TTOT,DTADJ)
         write(FILE(JUNIT),118) FRAG(JUNIT),TCHAR
 118     format(A7,A20)
         print*,' MYDUMP ',TTOT,TCHAR,J,FILE(JUNIT)
         IF(FRAG(JUNIT).EQ.'comm.1_')J=1
         IF(FRAG(JUNIT).EQ.'comm.2_')J=2
      OPEN (UNIT=J,STATUS='UNKNOWN',FORM='UNFORMATTED',FILE=FILE(JUNIT))
*
*     Also write params.h to help data transfer
            NPARTMP(1) = NMAX
            NPARTMP(2) = KMAX
            NPARTMP(3) = LMAX
            NPARTMP(4) = MMAX
            NPARTMP(5) = MLD
            NPARTMP(6) = MLR
            NPARTMP(7) = MLV
            NPARTMP(8) = MCL
            NPARTMP(9) = NCMAX
            NPARTMP(10) = NTMAX
*
            PRINT*,' W MYDUMP J,II,NPARTMP=',J,II,NPARTMP,
     *             ' ntot,npairs,nttot=',ntot,npairs,nttot,
     *      ' sum na+...+ns=',NA+NB+NC+ND+NE+NG+NL+NM+NO+NP+NQ+NS
            PRINT*,' NA-NS=',NA,NB,NC,ND,NE,NG,NL,NM,NO,NP,NQ,NS
*
            WRITE (J) NPARTMP
*     
            WRITE (J) ntot,npairs,nttot,ia,b,c,d,e,g,l,m,o,p,q,s
         END IF
       end if
*
        if(rank.eq.0)then
         IF(MOD(JJ-1,NCOMM).EQ.0)THEN
        WRITE (J) ((x(k,i),k=1,3),i=1,ntot),((x0(k,i),k=1,3),i=1,ntot),
     *   ((x0dot(k,i),k=1,3),i=1,ntot),((xdot(k,i),k=1,3),i=1,ntot),
     *   ((f(k,i),k=1,3),i=1,ntot),((fdot(k,i),k=1,3),i=1,ntot),
     *   (body(i),i=1,ntot),(rs(i),i=1,ntot),
     *   ((fi(k,i),k=1,3),i=1,ntot),((d1(k,i),k=1,3),i=1,ntot),
     *   ((d2(k,i),k=1,3),i=1,ntot),((d3(k,i),k=1,3),i=1,ntot),
     *   ((fr(k,i),k=1,3),i=1,ntot),((d1r(k,i),k=1,3),i=1,ntot),
     *   ((d2r(k,i),k=1,3),i=1,ntot),((d3r(k,i),k=1,3),i=1,ntot),
     *   (step(i),i=1,ntot),(t0(i),i=1,ntot),(stepr(i),i=1,ntot),
     *   (t0r(i),i=1,ntot),(timenw(i),i=1,ntot),(radius(i),i=1,ntot),
     *   (tev(i),i=1,ntot),
     *   (tev0(i),i=1,ntot),(body0(i),i=1,ntot),(epoch(i),i=1,ntot),
     *   (spin(i),i=1,ntot),(xstar(i),i=1,ntot),(zlmsty(i),i=1,ntot),
     *   ((fidot(k,i),k=1,3),i=1,ntot),((d0(k,i),k=1,3),i=1,ntot),
     *   ((frdot(k,i),k=1,3),i=1,ntot),((d0r(k,i),k=1,3),i=1,ntot),
     *   (kstar(i),i=1,ntot),(iminr(i),i=1,ntot),(name(i),i=1,ntot),
     *   cmbh,EPS_bh,raccr,qzero,r_crit,Mdisc,hz,eblckhl,e_corr,
     *   ((a_drag(k,i),k=1,3),i=1,ntot),ediss1,iaccr,idragf,e_ext,
     *	 (XMR(i),i=1,ntot),(RMR(i),i=1,ntot),(XINTERMASS(i),i=1,ntot),
     *   (XSLOPE(i),i=1,ntot),NParticles,irot_opt,t_diss_on,ROTOUT
*
        write (J) (aspn(i),i=1,ntot)
*
        write (J) ((u(k,i),k=1,4),i=1,npairs),((u0(k,i),k=1,4),i=1,
     *    npairs),((udot(k,i),k=1,4),i=1,npairs),((fu(k,i),k=1,4),i=1,
     *    npairs),((fudot(k,i),k=1,4),i=1,npairs),((fudot2(k,i),k=1,4),
     *    i=1,npairs),((fudot3(k,i),k=1,4),i=1,npairs),(h(i),i=1,
     *    npairs),(hdot(i),i=1,npairs),(hdot2(i),i=1,npairs),  
     *    (hdot3(i),i=1,npairs),(hdot4(i),i=1,npairs),(dtau(i),
     *    i=1,npairs),(tdot2(i),i=1,npairs),(tdot3(i),i=1,npairs),
     *    (r(i),i=1,npairs),(r0(i),i=1,npairs),(gamma(i),i=1,npairs),
     *    ((sf(k,i),k=1,7),i=1,npairs),(h0(i),i=1,npairs),((fp0(k,i), 
     *    k=1,4),i=1,npairs),((fd0(k,i),k=1,4),i=1,npairs),
     *    (kblist(i),i=1,10*npairs),(kslow(i),i=1,npairs),tblist
*
        write (J) (list(1,i),(list(k,i),k=2,list(1,i)+1),i=1,ntot)
*
        write (J) NXTLIMIT,NGHOSTS,NXTLST(1:NXTLIMIT+NGHOSTS),NXTLEN,
     *       NDTK(1:64),NDTMIN,NDTMAX,NXTLEVEL,
     *       (NLSTDELAY(K),K=1,NLSTDELAY(1)+1)
*
#ifdef TT
*** FlorentR
        write (J) ttunit,tnowsave,ttmode,nbtt,indtt,ikeypot(1:11)
        write (J) (((ttens(k,i,kk),k=1,3),i=1,3),kk=1,nbtt),
     *       ((tteff(k,i),k=1,3),i=1,3),((dtteff(k,i),k=1,3),i=1,3),
     *       (tttime(i),i=1,nbtt),(tteigen(k),k=1,3),
     &       ((tteigenv(k,i),k=1,3),i=1,3),(ttrtide(k),k=1,3)
*** FRenaud
#endif
*
*     Write event tracking arrays
        write (J) (XMOLDA(i),i=1,ntot),(KWOLDA(i),i=1,ntot),
     &            (XMOLDB(i),i=1,ntot),(KWOLDB(i),i=1,ntot)
*
*     Pulsar: independent dump record, bounded by NSCOUNT (not NMAX
*     or NTOT). PSR_*/PSRM_*/PSR_ACC_CE control params are not dumped
*     here; they are re-read from INPULSAR on restart (Sec 7.3).
*     Gated on KZ(29)>0 (IA(55) aliases KZ(29): COMMON/NAMES/ here is
*     the generic-array view of common6.h's COMMON/NAMES/, where
*     KZ(29) is the 55th INTEGER after NTOT/NPAIRS/NTTOT -- same
*     offset trick already used for NCOMM=IA(16) above) so the dump
*     byte stream is unchanged from pre-port when the feature is off,
*     per the KZ(29)=0 zero-impact guarantee.
        IF (IA(55).GT.0) THEN
        write (J) NSCOUNT
        write (J) (NAMENS(i),i=1,NSCOUNT),(NSTYPE(i),i=1,NSCOUNT),
     &            (NSSTAT(i),i=1,NSCOUNT),(XMNS(i),i=1,NSCOUNT),
     &            (BMAGNS(i),i=1,NSCOUNT),(PERIODNS(i),i=1,NSCOUNT),
     &            (PDOTNS(i),i=1,NSCOUNT),(AGENSX(i),i=1,NSCOUNT),
     &            (AGENS0(i),i=1,NSCOUNT),(BMAGNS0(i),i=1,NSCOUNT),
     &            (XMNS0(i),i=1,NSCOUNT)
        END IF
*
        END FILE J
        CLOSE (UNIT=J)
        END IF
        end if
*
      ELSE
        if(rank.eq.0) then
*
        J = II + 1
        OPEN (UNIT=J,STATUS='UNKNOWN',FORM='UNFORMATTED',FILE='comm.1')
           READ (J) NPARTMP

*     Safe check
            IF(NPARTMP(4).NE.INT(MMAX)) then
               write(6,*) 'Error! MMAX mismatch (Data:',NPARTMP(4),
     &             'Current:', MMAX
               call flush(6)
               call abort()
            END IF
*
           IF(NPARTMP(5).NE.INT(MLD)) then
              write(6,*) 'Error! MLD mismatch (Data:',NPARTMP(5),
     &             'Current:', MLD
              call flush(6)
              call abort()
           END IF

           IF(NPARTMP(6).NE.INT(MLR)) then
              write(6,*) 'Error! MLR mismatch (Data:',NPARTMP(6),
     &             'Current:', MLR
              call flush(6)
*             call abort()
           END IF

           IF(NPARTMP(7).NE.INT(MLV)) then
              write(6,*) 'Error! MLV mismatch (Data:',NPARTMP(7),
     &       'Current:', MLV
              call flush(6)
              call abort()
           END IF

           IF(NPARTMP(8).NE.INT(MCL)) then
              write(6,*) 'Error! MCL mismatch (Data:',NPARTMP(8),
     &        'Current:',MCL
              call flush(6)
              call abort()
           END IF

           IF(NPARTMP(9).NE.INT(NCMAX)) then
              write(6,*) 'Error! NCMAX mismatch (Data:',NPARTMP(9),
     &        'Current:',NCMAX
              call flush(6)
              call abort()
           END IF

           IF(NPARTMP(10).NE.INT(NTMAX)) then
              write(6,*) 'Error! NTMAX mismatch (Data:',NPARTMP(10),
     &            'Current:' ,NTMAX
              call flush(6)
              call abort()
           END IF
           
           READ (J) ntot,npairs,nttot,ia,b,c,d,e,g,l,m,o,p,q,s

            PRINT*,' R MYDUMP J,II,NPARTMP=',J,II,NPARTMP,
     *             ' ntot,npairs,nttot=',ntot,npairs,nttot,
     *      ' sum na+...+ns=',NA+NB+NC+ND+NE+NG+NL+NM+NO+NP+NQ+NS
            PRINT*,' NA-NS=',NA,NB,NC,ND,NE,NG,NL,NM,NO,NP,NQ,NS

        end if
*
        if (rank.eq.0.and.ntot.gt.nmax) then
          write (*,*) "DANGER NTOT ",ntot," > NMAX ",nmax,"!"
          call flush(6)
          stop
        end if

        if (rank.eq.0.and.npairs.gt.kmax) then
          write (*,*) "DANGER NPAIRS ",npairs," > KMAX ",kmax,"!"
          call flush(6)
          stop
        end if

        if (rank.eq.0.and.NPARTMP(3).gt.LMAX) then
          write (*,*) "DANGER OLD LMAX ",NPARTMP(3)," > NEW LMAX ",LMAX,
     &          "!"
          call flush(6)
          stop
        end if

        if(rank.eq.0)then 
        read (J) ((x(k,i),k=1,3),i=1,ntot),((x0(k,i),k=1,3),i=1,ntot),
     *   ((x0dot(k,i),k=1,3),i=1,ntot),((xdot(k,i),k=1,3),i=1,ntot),
     *   ((f(k,i),k=1,3),i=1,ntot),((fdot(k,i),k=1,3),i=1,ntot),
     *   (body(i),i=1,ntot),(rs(i),i=1,ntot),
     *   ((fi(k,i),k=1,3),i=1,ntot),((d1(k,i),k=1,3),i=1,ntot),
     *   ((d2(k,i),k=1,3),i=1,ntot),((d3(k,i),k=1,3),i=1,ntot),
     *   ((fr(k,i),k=1,3),i=1,ntot),((d1r(k,i),k=1,3),i=1,ntot),
     *   ((d2r(k,i),k=1,3),i=1,ntot),((d3r(k,i),k=1,3),i=1,ntot),
     *   (step(i),i=1,ntot),(t0(i),i=1,ntot),(stepr(i),i=1,ntot),
     *   (t0r(i),i=1,ntot),(timenw(i),i=1,ntot),(radius(i),i=1,ntot),
     *   (tev(i),i=1,ntot),
     *   (tev0(i),i=1,ntot),(body0(i),i=1,ntot),(epoch(i),i=1,ntot),
     *   (spin(i),i=1,ntot),(xstar(i),i=1,ntot),(zlmsty(i),i=1,ntot),
     *   ((fidot(k,i),k=1,3),i=1,ntot),((d0(k,i),k=1,3),i=1,ntot),
     *   ((frdot(k,i),k=1,3),i=1,ntot),((d0r(k,i),k=1,3),i=1,ntot),
     *   (kstar(i),i=1,ntot),(iminr(i),i=1,ntot),(name(i),i=1,ntot),
     *   cmbh,EPS_bh,raccr,qzero,r_crit,Mdisc,hz,eblckhl,e_corr,
     *   ((a_drag(k,i),k=1,3),i=1,ntot),ediss1,iaccr,idragf,e_ext,
     *	 (XMR(i),i=1,ntot),(RMR(i),i=1,ntot),(XINTERMASS(i),i=1,ntot),
     *   (XSLOPE(i),i=1,ntot),NParticles,irot_opt,t_diss_on,ROTOUT 
*
        read (J) (aspn(i),i=1,ntot)
*
        read (J) ((u(k,i),k=1,4),i=1,npairs),((u0(k,i),k=1,4),i=1,
     *    npairs),((udot(k,i),k=1,4),i=1,npairs),((fu(k,i),k=1,4),i=1,
     *    npairs),((fudot(k,i),k=1,4),i=1,npairs),((fudot2(k,i),k=1,4),
     *    i=1,npairs),((fudot3(k,i),k=1,4),i=1,npairs),(h(i),i=1,
     *    npairs),(hdot(i),i=1,npairs),(hdot2(i),i=1,npairs),
     *    (hdot3(i),i=1,npairs),(hdot4(i),i=1,npairs),(dtau(i),
     *    i=1,npairs),(tdot2(i),i=1,npairs),(tdot3(i),i=1,npairs),
     *    (r(i),i=1,npairs),(r0(i),i=1,npairs),(gamma(i),i=1,npairs),
     *    ((sf(k,i),k=1,7),i=1,npairs),(h0(i),i=1,npairs),((fp0(k,i),
     *    k=1,4),i=1,npairs),((fd0(k,i),k=1,4),i=1,npairs),
     *    (kblist(i),i=1,10*npairs),(kslow(i),i=1,npairs),tblist
*
         read (J) (list(1,i),(list(k,i),k=2,list(1,i)+1),i=1,ntot)
*
        read (J) NXTLIMIT,NGHOSTS,NXTLST(1:NXTLIMIT+NGHOSTS),NXTLEN,
     *       NDTK(1:64),NDTMIN,NDTMAX,NXTLEVEL,NLSTDELAY(1),
     *       (NLSTDELAY(K),K=2,NLSTDELAY(1)+1)

#ifdef TT
*** FlorentR
        read (J) ttunit,tnowsave,ttmode,nbtt,indtt,ikeypot(1:11)
        if (nbtt.gt.nbttmax.AND.TTMODE.EQ.1) then
           write (*,*) "DANGER NBTT > NBTTMAX !"
           stop
        end if

        read (J) (((ttens(k,i,kk),k=1,3),i=1,3),kk=1,nbtt),
     *       ((tteff(k,i),k=1,3),i=1,3),((dtteff(k,i),k=1,3),i=1,3),
     *       (tttime(i),i=1,nbtt),(tteigen(k),k=1,3),
     *       ((tteigenv(k,i),k=1,3),i=1,3),(ttrtide(k),k=1,3)

#endif

*     Read event tracking arrays (with backward compatibility)
        READ (J,ERR=100,END=100) 
     &       (XMOLDA(i),i=1,ntot),(KWOLDA(i),i=1,ntot),
     &       (XMOLDB(i),i=1,ntot),(KWOLDB(i),i=1,ntot)
        GO TO 101
 100    CONTINUE
*     Initialize to -1 if old format file without event tracking data
        write(0,*) 'XMOLD & KWOLD not found in comm.1; init to -1'
        XMOLDA(1:NMAX) = -1.0D0
        KWOLDA(1:NMAX) = -1
        XMOLDB(1:NMAX) = -1.0D0
        KWOLDB(1:NMAX) = -1
 101    CONTINUE

*     Pulsar: independent dump record. Only present when this dump was
*     written with KZ(29)>0 (mirrors the write-side gate; IA(55)
*     aliases KZ(29), see write-side comment above). When KZ(29)=0
*     the record was never written, so it must not be read here
*     either -- skipping it keeps a KZ(29)=0 restart byte-for-byte
*     unaware of PSR state, per the zero-impact guarantee. Still
*     IOSTAT-guarded for KZ(29)>0 restarts, since a dump written
*     before this record existed (or by an incompatible code version)
*     won't have it; do not silently continue such a run.
        IF (IA(55).GT.0) THEN
        READ (J,IOSTAT=IOPSR) NSCOUNT
        IF (IOPSR.NE.0) THEN
           CALL PSRREG_FATAL(
     &        'missing pulsar dump record; history cannot be rebuilt')
        ELSE
           IF (NSCOUNT.LT.0.OR.NSCOUNT.GT.NMAX) THEN
              write(6,*) 'FATAL ERROR: pulsar dump NSCOUNT out of',
     &             ' range: NSCOUNT=', NSCOUNT, ' NMAX=', NMAX
              call flush(6)
              CALL PSRREG_FATAL('invalid pulsar dump state')
           ENDIF
           READ (J,IOSTAT=IOPSR) (NAMENS(i),i=1,NSCOUNT),
     &          (NSTYPE(i),i=1,NSCOUNT),(NSSTAT(i),i=1,NSCOUNT),
     &          (XMNS(i),i=1,NSCOUNT),(BMAGNS(i),i=1,NSCOUNT),
     &          (PERIODNS(i),i=1,NSCOUNT),(PDOTNS(i),i=1,NSCOUNT),
     &          (AGENSX(i),i=1,NSCOUNT),(AGENS0(i),i=1,NSCOUNT),
     &          (BMAGNS0(i),i=1,NSCOUNT),(XMNS0(i),i=1,NSCOUNT)
           IF (IOPSR.NE.0) THEN
              write(6,*) 'FATAL ERROR: pulsar dump record truncated',
     &             ' or corrupt (IOSTAT=', IOPSR, ')'
              call flush(6)
              CALL PSRREG_FATAL('invalid pulsar dump state')
           ENDIF
        ENDIF
        ELSE
           NSCOUNT = 0
        ENDIF

        end if

*     Reinitialize KVEC
        DO K = 1,KMAX
           KVEC(2*K-1) = K
           KVEC(2*K) = K
        END DO

#ifdef PARALLEL
        call cputim(tt998)
        CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
        call cputim(tt999)
        if(rank.eq.0)ttbar = ttbar + (tt999-tt998)*60.
        if(rank.eq.0)ibarcount=ibarcount+1
*
         CALL MPI_BCAST(ntot,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(npairs,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(nttot,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(IA(1),NA,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(B(1),NB,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(C(1),NC,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(D(1),ND,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(E(1),NE,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(G(1),NG,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(L(1),NL,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(M(1),NM,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(O(1),NO,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(P(1),NP,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(Q(1),NQ,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
         CALL MPI_BCAST(S(1),NS,MPI_REAL4,0,MPI_COMM_WORLD,ierr)
*
       CALL MPI_BCAST(X(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XDOT(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(X0(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(X0DOT(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(F(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FDOT(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FI(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D1(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D2(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D3(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FR(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D1R(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D2R(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D3R(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FIDOT(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D0(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FRDOT(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(D0R(1,1),3*NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(BODY(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(RS(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(STEP(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(T0(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(STEPR(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(T0R(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(TIMENW(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(RADIUS(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(TEV(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(TEV0(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(BODY0(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(EPOCH(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(SPIN(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XSTAR(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ZLMSTY(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(KSTAR(1),NTOT,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(IMINR(1),NTOT,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(cmbh,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(eps_bh,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(raccr,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(qzero,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(r_crit,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(Mdisc,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(hz,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(eblckhl,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(e_corr,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(a_drag(1,1),3*NTOT,MPI_REAL8,0,
     &                                   MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ediss1,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(iaccr,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(idragf,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(e_ext,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XMR(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(RMR(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr) 
       CALL MPI_BCAST(XINTERMASS(1),NTOT,MPI_REAL8,0,
     &                                   MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XSLOPE(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NParticles,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)                             
       CALL MPI_BCAST(irot_opt,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(t_diss_on,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ROTOUT,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
*
       CALL MPI_BCAST(ASPN(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
*
       CALL MPI_BCAST(SF(1,1),7*NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(U(1,1),4*NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(U0(1,1),4*NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(UDOT(1,1),4*NPAIRS,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FU(1,1),4*NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FUDOT(1,1),4*NPAIRS,MPI_REAL8,0,
     &                                      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FUDOT2(1,1),4*NPAIRS,MPI_REAL8,0,
     &                                      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FUDOT3(1,1),4*NPAIRS,MPI_REAL8,0,
     &                                      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FP0(1,1),4*NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(FD0(1,1),4*NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(H(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(HDOT(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(HDOT2(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(HDOT3(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(HDOT4(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(DTAU(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(TDOT2(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(TDOT3(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(R(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(R0(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(GAMMA(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(H0(1),NPAIRS,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(TBLIST,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(KBLIST(1),10*NPAIRS,MPI_INTEGER,0,
     &                                      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(KSLOW(1),NPAIRS,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(DTGW(1),NPAIRS,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NAME(1),NTOT,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
*
           iinl = NTOT
*
           inl = iinl/iisize
           jsize = iisize*inl
           idiff = iinl - jsize
           irun = 0
*
           do ix = 1,iisize
              inum(ix)=inl
              if(ix.le.idiff)inum(ix) = inum(ix) + 1
              ista(ix) = irun+1
              if(ista(ix).gt.iinl)inum(ix) = 0
              irun = irun + inum(ix)
           end do
*
           do ix = 1,iisize
       CALL MPI_BCAST(LIST(1,ista(ix)),LMAX*inum(ix),MPI_INTEGER,0,
     &                                      MPI_COMM_WORLD,ierr)
           end do
       CALL MPI_BCAST(NXTLIMIT,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NXTLST(1),NMAX,MPI_INTEGER,0,MPI_COMM_WORLD,
     &      ierr)
       CALL MPI_BCAST(NXTLEN,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NDTK(1),64,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NDTMIN,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NDTMAX,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NXTLEVEL,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NLSTDELAY(1),NDELAYMAX,MPI_INTEGER,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NGHOSTS,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
*
#ifdef TT
       CALL MPI_BCAST(ttunit,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(tnowsave,1,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ttmode,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(nbtt,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(INDTT,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ikeypot(1),11,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ttens(1,1,1),9*nbtt,MPI_REAL8,0,MPI_COMM_WORLD,
     &      ierr)
       CALL MPI_BCAST(tteff(1,1),9,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(dtteff(1,1),9,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(tttime(1),nbtt,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(tteigen(1),3,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(tteigenv(1,1),9,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(ttrtide(1),3,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
#endif
*
*     Broadcast event tracking arrays
       CALL MPI_BCAST(XMOLDA(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(KWOLDA(1),NTOT,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XMOLDB(1),NTOT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(KWOLDB(1),NTOT,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
*
*     Pulsar: broadcast the dynamic state read above (1:NSCOUNT only).
       CALL MPI_BCAST(NSCOUNT,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
       IF (NSCOUNT.GT.0) THEN
       CALL MPI_BCAST(NAMENS(1),NSCOUNT,MPI_INTEGER,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NSTYPE(1),NSCOUNT,MPI_INTEGER,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(NSSTAT(1),NSCOUNT,MPI_INTEGER,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XMNS(1),NSCOUNT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(BMAGNS(1),NSCOUNT,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(PERIODNS(1),NSCOUNT,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(PDOTNS(1),NSCOUNT,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(AGENSX(1),NSCOUNT,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(AGENS0(1),NSCOUNT,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(BMAGNS0(1),NSCOUNT,MPI_REAL8,0,
     &      MPI_COMM_WORLD,ierr)
       CALL MPI_BCAST(XMNS0(1),NSCOUNT,MPI_REAL8,0,MPI_COMM_WORLD,ierr)
       ENDIF
*
       call cputim(tt998)
       CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
       call cputim(tt999)
       if(rank.eq.0)ttbar = ttbar + (tt999-tt998)*60.
       if(rank.eq.0)ibarcount=ibarcount+1
#endif         
*
*     All restored arrays (including MPI broadcasts) are now available.
      CALL PSRREG_RESTART
      END IF
*
      RETURN
*
      END
