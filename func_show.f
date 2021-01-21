
**********************************************************************
      function  fad(T,coniv,adniv)
*----------------------------------------------------------
*
*    Berechnung der Feuchtadiabatentemperatur in Kelvin
*    
*    Input:
*
*    T:          Kondensationsniveautemperature in Kelvin
*    coniv:      Kondensationsniveau (ccl, lcl) in mbar
*    adniv:      Feuchtadiabatenniveau in mbar 
*        
*----------------------------------------------------------

cc   Dampfdruck nach Kondo (1974)
    
      E(T)=6.11*exp(17.27*(T-273.16)/(T-35.86))
      Q(P,EE)=0.622*EE/(P-EE)

      C=598.0/0.241

cc   obere Schranke der Feuchtadiabatentemperature in adniv mbar
cc   und gleichzeitig der Sollwert der aequivalentpotentiellen
cc   Temperatur der Feuchtadiabate

      index=0
      alt=9999.0

cc   Mischungsverhaeltnis im Ausgangspunkt (entspricht ccl)

      qm=Q(coniv,E(T))
      soll=T*(1.0+0.46*qm)*exp(C*qm/T)*(adniv/coniv)**(2./7.)
      os=soll
      if(coniv.gt.adniv)  go to 7
      go to 8

cc   Kondensationsniveau (=Ausgangspunkt der Adiabate) oberhalb
cc   des Feuchtadiabatenniveaus, d.h. Verlauf der Feuchtadiabate 
cc   ueber dem Ausgangsniveau

  7   continue
      us=T*(adniv/coniv)**(2.0/7.0)
      go to 3

cc   Adiabtenverlauf unterhalb des Kondensationsniveaus, d.h. eine
cc   Art Wet Bulb Temperature

  8   continue
      us=T

  3   continue
      fad=(us+os)*0.5
      if(abs(fad-alt).le.0.2) go to 10
      index=index+1
      if(index.gt.30) stop 'Feuchtadiabate nicht konvergent'
      qm=Q(adniv,E(fad))
      if(qm.gt.0.and.qm.le.0.7) go to 6

cc   Wenn qm nicht im Range 0<qm<0.7 [Kg/Kg]

      haben=600.0
      go to 4

cc   qm im regulaeren Range

  6   continue      
      haben=fad*(1.0+0.46*qm)*exp(C*qm/fad)
  4   continue
      alt=fad
      if(soll-haben)  1,1,2
  1   continue
      os=fad
      go to 3
  2   continue
      us=fad
      go to 3
 10   continue
      if(abs(soll-haben).le.4) return
      stop 'Feuchtadiabatentemperatur falsch'

      end
 


	real function es(T) ! T in K; es in Pa
	implicit none

	real T
	real, parameter :: e0=610.8, a=17.27, b=35.86, cT=273.15

	es=e0*exp(a*(T-cT)/(T-b))

	return
	end function





	subroutine showalter(RF850,T850,T500,shw_ix)
	real RF850,T850,T500,shw_ix,ee,tau,Thkn,phkn

         ee=(RF850/100.0)*6.11*exp(17.27*T850/(T850+237.3))
	 
         if(ee.lt.0.01) ee=0.01
         tau=(35.86*alog(ee)-4782.377174)/(alog(ee)-19.07992677)
         Thkn=(T850+273.16)-0.0098*(125.0*((T850+273.16)-tau))
         phkn=850.0*(Thkn/(T850+273.16))**3.5
	 shw_ix=(T500+273.16)-fad(Thkn,phkn,500.0)

	return
	end


