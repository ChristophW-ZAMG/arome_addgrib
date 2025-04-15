#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>
#include <time.h>


/*
 * This prog reads LWC, T, P from GRIB and creates a new GRIB record 
 * with Visibility at Surface, according to Gultepe et al. 2006
 *
 */

float max (float a, float b)
{
  if (a>b) return a;
  else return b;
}

float min (float a, float b)
{
  if (a<b) return a;
  else return b;
}



float *visibility(float *P15, float *P50, float *T15, float *T50, float *RH15, float *RH50, float *LWC15, float *LWC50, int ny, float *VISIB  ) {

 int a, b;
 float LWmean, Rmean, vgult, vrel;

 for (b = 0; b < ny; b++) {
   LWmean = ((P15[b]/287.04/T15[b])*(LWC15[b])+(P50[b]/287.04/T50[b])*(LWC50[b]))/2.;
   
   if (LWmean>=9.e-8) {
       vgult=0.0219*pow(LWmean,-0.9603);
   } else {
       vgult=999999.;
   }
   Rmean=min(1.,(RH15[b]+RH50[b])/2.);
   vrel=67700.*pow((1.-Rmean),(0.67));
   
   VISIB[b] = max(10.,min(vgult,vrel));
   
 }
 
 return VISIB;
 exit(0);
}




