#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>
#include <time.h>

#include "gribw.h"
#include "pds4.h"
#include "gds.h"
#include "pdstool.h"

/*
 * This prog reads SPECSURFGEOPOTENTIAL from GRIB and creates a new GRIB record 
 * with GEOPOTENTIAL HEIGHT at Surface ( = Model Orography)
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann
 *
 */

#define SPECSURFGEOPOTEN 176
#define GEOPOTENTIAL_HEIGHT 7
#define LEVELTYPE 1

int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *phipds, *phigds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev;
    float *array, **PHI_SURF, **PHI_HGT_SURF;
    double prs;   

    /* open up all files */

    if (argc != 3) {
	fprintf(stderr, "%s [in gribfile] [out gribfile]\n", argv[0]);
	exit(8);
    }
    if ((input = fopen(argv[1],"rb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[1]);
        exit(7);
    }
    if ((output = fopen(argv[2],"wb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[2]);
        exit(7);
    }

    pos = 0;
    for(;;) {   /* loop over all records */

            len_grib = rd_grib_msg(input, pos, &pds, &gds, &bms, &bds);
            if (len_grib <= 0) break;

	    if (PDS_PARAM(pds) == SPECSURFGEOPOTEN && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PHI_SURF = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PHI_SURF[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  PHI_SURF[a][b] = array[i];
		  i++;
		  }
		 }
		 
         if ((phipds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure phipds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) phipds[i] = pds[i];
         phipds = PDStool(phipds,P_param(GEOPOTENTIAL_HEIGHT),P_end);
	 
	 if ((phigds = malloc(GDS_LEN(gds))) == NULL) {
          fprintf(stderr,"malloc failure phigds\n");
          exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) phigds[i] = gds[i];
          free(array);
	 }
	    pos += len_grib;
    }   /* loop over all records is done */
    
      
 /* Start the conversion to Geopotential Height */

    PHI_HGT_SURF = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     PHI_HGT_SURF[a] = (float *) malloc(ny * sizeof(float));
    }
 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
   PHI_HGT_SURF[a][b] = 0.102 * PHI_SURF[a][b]; /* m**s/s**2 ---> gpm */
  }
 }
 
 /*********************************************/
 /* Write out the GRIB record for Geopotential Height at Surface (= Model Orography): */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = PHI_HGT_SURF[a][b];
		  i++;
		  }
		 }		 
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(phipds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(phipds, array, nxny);
                wrt_grib_msg(output, phipds, phigds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
 
 /* deallocate all fields that are already unnecessary: */

		    for (a = 0; a < nx; a++) {
		      free(PHI_HGT_SURF[a]);
		      free(PHI_SURF[a]);
		    }
		    free(PHI_HGT_SURF);
 		    free(PHI_SURF);

/* Deallocation done */

 fclose(input);
 fclose(output);

    exit(0);
}




