#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>


/*
 * This prog reads T and PHI from GRIB and creates GRIB records 
 * with T in different height niveaus above msl.
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for T calculation for different height niveaus above msl
 * adapted by F.Weidle to get rid of gribex
 */

extern void vertintpollinextra_(float *, float *, int *, float *, float *);

float *temponheights(float *HGT_arr3d, float *T_arr3d, int nx, int ny, int nlev, float height_search, float *TTm){
    int a, b, ilev, nlev_tmp;
    float  *tthelpf, *hgthelpf, val;
      
/* Now start the calculation of some temperatures on height levels:*/

    tthelpf = (float *) malloc(nlev * sizeof(float));
    hgthelpf = (float *) malloc(nlev * sizeof(float));

    nlev_tmp = nlev;
    for (a = 0; a < nx; a++) {
     for (b = 0; b < ny; b++) {
      for (ilev = 0; ilev < nlev; ilev++) {
       tthelpf[ilev] = T_arr3d[ilev*nx*ny+a*ny+b];
       hgthelpf[ilev] = HGT_arr3d[ilev*nx*ny+a*ny+b];
      }
      vertintpollinextra_(hgthelpf,tthelpf,&nlev_tmp,&height_search,&val);
      TTm[a*ny+b]=val;
     }
    }
    return TTm;
    exit(0);
}




