#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>
#include <time.h>
/* 
 * Hourly symbol and ww
 */

float *symbolww(float *PREC_PLUIE2, float *PREC_PLUIE1, float *PREC_NEIGE2, float *PREC_NEIGE1, float *PREC_GRAUPEL2, float *PREC_GRAUPEL1, float *TCC, float *SHOWI, int nx, int *SYMB, int *WW) {
    int a;
    float *LIQUID_PRECIP, *SOLID_PRECIP, *TOTAL_PRECIP;
    float loc_prec,loc_sn,loc_swi,loc_tcc;
    int loc_tincr,loc_symb,loc_ww;

 /* Start the de-cumulation of precipitations:  */

  LIQUID_PRECIP = (float *) malloc(nx * sizeof(float*));
  SOLID_PRECIP = (float *) malloc(nx * sizeof(float*));
  TOTAL_PRECIP = (float *) malloc(nx * sizeof(float*));

  for (a = 0; a < nx; a++) {
   LIQUID_PRECIP[a] = PREC_PLUIE2[a]-PREC_PLUIE1[a];
   SOLID_PRECIP[a] = (PREC_NEIGE2[a]+PREC_GRAUPEL2[a])-(PREC_NEIGE1[a]+PREC_GRAUPEL1[a]);
   TOTAL_PRECIP[a] = LIQUID_PRECIP[a] + SOLID_PRECIP[a];
   if (LIQUID_PRECIP[a] < 0.0) LIQUID_PRECIP[a]=0.0;
   if (SOLID_PRECIP[a] < 0.0) SOLID_PRECIP[a]=0.0;
   if (TOTAL_PRECIP[a] < 0.0) TOTAL_PRECIP[a]=0.0;

  }

  for (a = 0; a < nx; a++) {
    loc_prec=TOTAL_PRECIP[a];
    loc_sn=SOLID_PRECIP[a];
    loc_swi=SHOWI[a];
    loc_tcc=TCC[a]*100.;
    loc_tincr=1;
    make_symbol_and_ww_(&loc_prec,&loc_sn,&loc_swi,&loc_tcc,&loc_tincr,&loc_symb,&loc_ww);
    SYMB[a]=loc_symb*1.;
    WW[a]=loc_ww*1.;
  }

  return SYMB, WW;
  exit(0);
}
