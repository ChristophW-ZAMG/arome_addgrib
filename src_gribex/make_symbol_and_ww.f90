  subroutine make_symbol_and_ww (PREC,SN,SWI,TCC,TINCR,SYMB,WW)
  implicit none

  integer, intent (in) :: TINCR
  real, intent (in) :: PREC,SN,SWI,TCC
  integer, intent (out) :: SYMB, WW

  integer :: symb2ww, period
  real :: stlim,stlim2,slim,mlim,minrr,cclimit(5),shwlimit(5),RR
  real :: l_rr,l_prec,l_sn,l_tcc,l_swi
  integer :: l_symb, l_ww

  data cclimit /10.,30.,60.,90.,200./
  data shwlimit /-3.,-1.5,0.,1.5,3./

  period=TINCR
  stlim=10.*((float(period))**(1./3.)) 	! Sonderlimit fuer starkes Gewitter
  stlim2=8.*((float(period))**(1./3.))	! Sonderlimit fuer maessiges Gewitter
  slim=5.*sqrt(float(period)) 		! Limit fuer starken Niederschlag
  mlim=1.*sqrt(float(period))		! Limit fuer maessigen Niederschlag
  minrr=0.1*sqrt(float(period))		! Limit fuer Niederschlagssymbol

    SYMB = 255
    WW = 255

    l_rr = PREC - SN
    l_prec = PREC
    l_sn = SN
    l_tcc = TCC
    l_swi = SWI
    
    IF (l_prec.LE.minrr) THEN	! kein Niederschlag

        if (l_tcc.LT.cclimit(1)) then
		l_symb=1			 	  	! sonnig
        elseif (l_tcc.GE.cclimit(1).AND.l_tcc.LT.cclimit(2)) then 	
		l_symb=2			 	  	! heiter
        elseif (l_tcc.GE.cclimit(2).AND.l_tcc.LT.cclimit(3)) then 	
		l_symb=3			 	  	! wolkig
        elseif (l_tcc.GE.cclimit(3).AND.l_tcc.LT.cclimit(4)) then 	
		l_symb=4			 	  	! stark bewoelkt
        elseif (l_tcc.GE.cclimit(4)) then
		l_symb=5			 	  	! bedeckt
	endif


    ELSE 	! mit Niederschlag

        IF (l_prec.LE.mlim) THEN	! leichter Niederschlag
		IF (l_tcc.LT.80.) THEN	!  Bewoelkung < 80
			IF (l_swi.GT.shwlimit(5)) THEN			! stabil
				l_symb=17 				! l. Regen+Sonne, F
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=20 	! l. Schneeregen+Sonne, Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=23 	! l. Schneefall+Sonne, L
			ELSEIF (l_swi.GT.shwlimit(4).AND.l_swi.LE.shwlimit(5)) THEN	! stabil - labil
				l_symb=17 				! l. Regen+Sonne, F
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=20 	! l. Schneeregen+Sonne, Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=23 	! l. Schneefall+Sonne, L
			ELSEIF (l_swi.GT.shwlimit(3).AND.l_swi.LE.shwlimit(4)) THEN	! labil
				l_symb=26 				! l. Regengewitter+Sonne U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=20 	! l. Schneeregen+Sonne, Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=23 	! l. Schneefall+Sonne, L
			ELSEIF (l_swi.GT.shwlimit(2).AND.l_swi.LE.shwlimit(3)) THEN	! sehr labil
				l_symb=26 				! l. Regengewitter+Sonne U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=29 	! l. Schneeregengewitter+Sonne, W
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=31 	! l. Schneegewitter+Sonne Y
			ELSEIF (l_swi.LE.shwlimit(2)) THEN		! extrem labil
				l_symb=26 				! l. Regengewitter+Sonne U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=29 	! l. Schneeregengewitter+Sonne, W
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=31 	! l. Schneegewitter+Sonne Y
			ENDIF
		ELSE 			!  Bewoelkung > 80
			IF (l_swi.GT.shwlimit(5)) THEN			! stabil
				l_symb=8 				! l. Regen J
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=11 	! l. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=14 	! l. Schneefall N
			ELSEIF (l_swi.GT.shwlimit(4).AND.l_swi.LE.shwlimit(5)) THEN	! stabil - labil
				l_symb=8 				! l. Regen J
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=11 	! l. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=14 	! l. Schneefall N
			ELSEIF (l_swi.GT.shwlimit(3).AND.l_swi.LE.shwlimit(4)) THEN	! labil	
				l_symb=8 				! l. Regen J
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=11 	! l. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=14 	! l. Schneefall N
			ELSEIF (l_swi.GT.shwlimit(2).AND.l_swi.LE.shwlimit(3)) THEN	! sehr labil
				l_symb=26 				! l. Regengewitter U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=12 	! m. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=15 	! m. Schneefall O
			ELSEIF (l_swi.LE.shwlimit(2)) THEN		! extrem labil				
				l_symb=27 				! m. Regengewitter U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=12 	! m. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=15 	! m. Schneefall O
			ENDIF
		ENDIF 			!  Bewoelkungs-IF ENDE


	ELSEIF (l_prec.GT.mlim.AND.l_prec.LE.slim) THEN	! leichter bis starker Niederschlag




		IF (l_tcc.LT.80.) THEN	!  Bewoelkung < 80
			IF (l_swi.GT.shwlimit(5)) THEN			! stabil
				l_symb=18 				! m. Regen+Sonne, F
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=21 	! m. Schneeregen+Sonne, Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=24 	! m. Schneefall+Sonne, L
			ELSEIF (l_swi.GT.shwlimit(4).AND.l_swi.LE.shwlimit(5)) THEN	! stabil - labil
				l_symb=18 				! m. Regen+Sonne, F
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=21 	! m. Schneeregen+Sonne, Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=24 	! m. Schneefall+Sonne, L
			ELSEIF (l_swi.GT.shwlimit(3).AND.l_swi.LE.shwlimit(4)) THEN	! labil
				l_symb=27 				! m. Regengewitter+Sonne U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=29 	! l. Schneeregengewitter+Sonne, W
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=31 	! l. Schneegewitter+Sonne Y
			ELSEIF (l_swi.GT.shwlimit(2).AND.l_swi.LE.shwlimit(3)) THEN	! sehr labil
				l_symb=27 				! m. Regengewitter+Sonne U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=29 	! l. Schneeregengewitter+Sonne, W
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=31 	! l. Schneegewitter+Sonne Y
			ELSEIF (l_swi.LE.shwlimit(2)) THEN		! extrem labil
				l_symb=27 				! m. Regengewitter+Sonne U
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=29 	! l. Schneeregengewitter+Sonne, W
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=31 	! l. Schneegewitter+Sonne Y
			ENDIF
		ELSE 			!  Bewoelkung > 80
			IF (l_swi.GT.shwlimit(5)) THEN			! stabil
				l_symb=9 				! m. Regen H
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=12 	! m. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=15 	! m. Schneefall O
			ELSEIF (l_swi.GT.shwlimit(4).AND.l_swi.LE.shwlimit(5)) THEN	! stabil - labil
				l_symb=9 				! m. Regen H
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=12 	! m. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=15 	! m. Schneefall O
			ELSEIF (l_swi.GT.shwlimit(3).AND.l_swi.LE.shwlimit(4)) THEN	! labil	
				l_symb=9 				! m. Regen H
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=12 	! m. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=15 	! m. Schneefall O
			ELSEIF (l_swi.GT.shwlimit(2).AND.l_swi.LE.shwlimit(3)) THEN	! sehr labil
				l_symb=28 				! s. Regengewitter V
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=13 	! s. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=16 	! s. Schneefall P
			ELSEIF (l_swi.LE.shwlimit(2)) THEN		! extrem labil				
				l_symb=28 				! s. Regengewitter V
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=30 	! s. Schneeregengewitter X
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=32 	! s. Schneegewitter Z
			ENDIF
		ENDIF 			!  Bewoelkungs-IF ENDE

	ELSE 			! starker Niederschlag



		IF (l_tcc.LT.80.) THEN	!  Bewoelkung < 80
			IF (l_swi.GT.shwlimit(5)) THEN			! stabil
				l_symb=19 				! s. Regen+Sonne G
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=22 	! s. Schneeregen+Sonne Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=25 	! s. Schneefall+Sonne L
			ELSEIF (l_swi.GT.shwlimit(4).AND.l_swi.LE.shwlimit(5)) THEN	! stabil - labil
				l_symb=19 				! s. Regenschauer+Sonne G
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=22 	! s. Schneeregenschauer+Sonne Q
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=25 	! s. Schneeschauer+Sonne L
			ELSEIF (l_swi.GT.shwlimit(3).AND.l_swi.LE.shwlimit(4)) THEN	! labil
				IF (l_prec.GE.stlim) THEN
					l_symb=27 				! maessiges Regengewitter U
				ELSEIF (l_prec.GE.stlim2.AND.l_prec.LT.stlim) THEN
					l_symb=27 				! maessiges Regengewitter U
				ELSE
					l_symb=27 				! maessiges Regengewitter U
				ENDIF
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=29 	! m. Schneeregengewitter+Sonne W
					ELSE
						l_symb=29 	! m. Schneeregengewitter+Sonne W
					ENDIF
				ENDIF
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=31 	! m. Schneegewitter+Sonne Y
					ELSE
						l_symb=31 	! m. Schneegewitter+Sonne Y
					ENDIF
				ENDIF
			ELSEIF (l_swi.GT.shwlimit(2).AND.l_swi.LE.shwlimit(3)) THEN	! sehr labil
				IF (l_prec.GE.stlim) THEN
					l_symb=27 				! maessiges Regengewitter U
				ELSEIF (l_prec.GE.stlim2.AND.l_prec.LT.stlim) THEN
					l_symb=27 				! maessiges Regengewitter U
				ELSE
					l_symb=27 				! maessiges Regengewitter U
				ENDIF
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=29 	! m. Schneeregengewitter+Sonne W
					ELSE
						l_symb=29 	! m. Schneeregengewitter+Sonne W
					ENDIF
				ENDIF
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=31 	! m. Schneegewitter+Sonne Y
					ELSE
						l_symb=31 	! m. Schneegewitter+Sonne Y
					ENDIF
				ENDIF
			ELSEIF (l_swi.LE.shwlimit(2)) THEN		! extrem labil
				IF (l_prec.GE.stlim) THEN
					l_symb=28 				! schweres Regengewitter V
				ELSEIF (l_prec.GE.stlim2.AND.l_prec.LT.stlim) THEN
					l_symb=27 				! maessiges Regengewitter U
				ELSE
					l_symb=27 				! maessiges Regengewitter U
				ENDIF
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=30 	! s. Schneeregengewitter+Sonne X
					ELSE
						l_symb=29 	! m. Schneeregengewitter+Sonne W
					ENDIF
				ENDIF
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=32 	! s. Schneegewitter+Sonne Z
					ELSE
						l_symb=31 	! m. Schneegewitter+Sonne Y
					ENDIF
				ENDIF
			ENDIF
		ELSE 			!  Bewoelkung > 80
			IF (l_swi.GT.shwlimit(5)) THEN			! stabil
				l_symb=10 				! s. Regen I
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=13 	! s. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=16 	! s. Schneefall P
			ELSEIF (l_swi.GT.shwlimit(4).AND.l_swi.LE.shwlimit(5)) THEN	! stabil - labil
				l_symb=10 				! s. Regen I
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) l_symb=13 	! s. Schneeregen R
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) l_symb=16 	! s. Schneefall P
			ELSEIF (l_swi.GT.shwlimit(3).AND.l_swi.LE.shwlimit(4)) THEN	! labil
				IF (l_prec.GE.stlim) THEN
					l_symb=10 				! s. Regen I
				ELSEIF (l_prec.GE.stlim2.AND.l_prec.LT.stlim) THEN
					l_symb=10 				! s. Regen I
				ELSE
					l_symb=10 				! s. Regen I
				ENDIF
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=13 	! s. Schneeregen R
					ELSE
						l_symb=12 	! m. Schneeregen R
					ENDIF
				ENDIF
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=16 	! m. Schneegewitter+Sonne Y
					ELSE
						l_symb=15 	! m. Schneegewitter+Sonne Y
					ENDIF
				ENDIF
			ELSEIF (l_swi.GT.shwlimit(2).AND.l_swi.LE.shwlimit(3)) THEN	! sehr labil
				IF (l_prec.GE.stlim) THEN
					l_symb=28 				! schweres Regengewitter V
				ELSEIF (l_prec.GE.stlim2.AND.l_prec.LT.stlim) THEN
					l_symb=28 				! schweres Regengewitter V
				ELSE
					l_symb=28 				! schweres Regengewitter V
				ENDIF
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=30 	! s. Schneeregengewitter X
					ELSE
						l_symb=13 	! s. Schneeregen R
					ENDIF
				ENDIF
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=32 	! s. Schneegewitter Z
					ELSE
						l_symb=16 	! s. Schneefall P
					ENDIF
				ENDIF
			ELSEIF (l_swi.LE.shwlimit(2)) THEN		! extrem labil
				IF (l_prec.GE.stlim) THEN
					l_symb=28 				! schweres Regengewitter V
				ELSEIF (l_prec.GE.stlim2.AND.l_prec.LT.stlim) THEN
					l_symb=28 				! schweres Regengewitter V
				ELSE
					l_symb=28 				! schweres Regengewitter V
				ENDIF
				IF (l_rr.GT.0.0.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=30 	! s. Schneeregengewitter X
					ELSE
						l_symb=13 	! s. Schneeregen R
					ENDIF
				ENDIF
				IF (l_rr.LT.0.05.AND.l_sn.GT.0.0) THEN
					IF (l_prec.GE.stlim) THEN
						l_symb=32 	! s. Schneegewitter Z
					ELSE
						l_symb=16 	! s. Schneefall P
					ENDIF
				ENDIF
			ENDIF
		ENDIF 			!  Bewoelkungs-IF ENDE
	ENDIF 			! Niederschlags-LIMIT - IF ENDE
    ENDIF ! Niederschlags-IF ZUENDE

    l_ww = symb2ww(l_symb)

    SYMB = l_symb
    WW = l_ww
!    print*, l_rr, l_prec, l_sn, l_tcc, l_swi, l_symb, l_ww

  return
  end subroutine




  integer function symb2ww(SYM)
  implicit none

  integer SYM,WWW
  
  if (SYM.eq.1) WWW=0
  if (SYM.eq.2) WWW=0
  if (SYM.eq.3) WWW=0
  if (SYM.eq.4) WWW=0
  if (SYM.eq.5) WWW=0
  if (SYM.eq.8) WWW=61
  if (SYM.eq.9) WWW=63
  if (SYM.eq.10) WWW=65
  if (SYM.eq.11) WWW=68
  if (SYM.eq.12) WWW=69
  if (SYM.eq.13) WWW=69
  if (SYM.eq.14) WWW=71
  if (SYM.eq.15) WWW=73
  if (SYM.eq.16) WWW=75
  if (SYM.eq.17) WWW=80
  if (SYM.eq.18) WWW=81
  if (SYM.eq.19) WWW=81
  if (SYM.eq.20) WWW=83
  if (SYM.eq.21) WWW=84
  if (SYM.eq.22) WWW=84
  if (SYM.eq.23) WWW=85
  if (SYM.eq.24) WWW=86
  if (SYM.eq.25) WWW=86
  if (SYM.eq.26) WWW=95
  if (SYM.eq.27) WWW=95
  if (SYM.eq.28) WWW=97
  if (SYM.eq.29) WWW=95
  if (SYM.eq.30) WWW=97
  if (SYM.eq.31) WWW=95
  if (SYM.eq.32) WWW=97

  symb2ww = WWW

  return
  end function

