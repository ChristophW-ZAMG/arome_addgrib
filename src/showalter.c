#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>
#include <time.h>

/*
 * This prog reads T850, T500, RH850 from GRIB and creates a new GRIB record 
 * with snowline
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for SHOWALTER calculation
 * adapted by F.Weidle to get rid of gribex
 */


#define sqr(x)	((x)*(x))

float *showalter(float *T850, float *T500, float *RH850, int ny, float *showalter2d) {
    int b;
    float xx1,xx2,xx3,xx4;

    /* Start the calculation of Showalter Index:  */

  for (b = 0; b < ny; b++) {
  
   xx1=RH850[b];
   xx2=T850[b];
   xx3=T500[b];
   xx4=-999.;
   showalter_(&xx1,&xx2,&xx3,&xx4);
  
   showalter2d[b]=xx4;
  }
 
  return showalter2d;
    exit(0);
}




