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
 * This prog reads 3 types of precipitation from GRIB and creates a new GRIB record 
 * with total precipitation
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for Total precipitation calculation
 *
 */

#define ACCNEIGE 197
#define ACCPLUIE 198
#define ACCGRAUPEL 199
#define PREC_TOTAL 61
#define LEVELTYPE 1

int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *rrtotpds, *rrtotgds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev;
    float *array, **NEIGE_, **PLUIE_, **NEI_CON, **GRAUPEL_;
    float **RR_TOT;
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

	    if (PDS_PARAM(pds) == ACCNEIGE && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   NEIGE_ = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       NEIGE_[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  NEIGE_[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }
	    else if (PDS_PARAM(pds) == ACCPLUIE && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PLUIE_ = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PLUIE_[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  PLUIE_[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
         if ((rrtotpds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure rrtotpds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) rrtotpds[i] = pds[i];
         rrtotpds = PDStool(rrtotpds,P_param(PREC_TOTAL),P_end);
	 
	 if ((rrtotgds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure rrtotgds\n");
         exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) rrtotgds[i] = gds[i];
		 
	    }
	    
	    else if (PDS_PARAM(pds) == ACCGRAUPEL && PDS_L_TYPE(pds) == LEVELTYPE) {
	    	nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		   GRAUPEL_ = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       GRAUPEL_[a] = (float *) malloc(ny * sizeof(float));
		    }

                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  GRAUPEL_[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }
	    
	    pos += len_grib;
    }   /* loop over all records is done */
    
      
 /* Start the summation of Total precipitation:  */

    RR_TOT = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     RR_TOT[a] = (float *) malloc(ny * sizeof(float));
    }
 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
   RR_TOT[a][b] = NEIGE_[a][b]+PLUIE_[a][b]+GRAUPEL_[a][b];
  /* fprintf(stdout,"%f %f %f %f %f\n", NEIGE_[a][b],PLUIE_[a][b],GRAUPEL_[a][b],RR_TOT[a][b]); */
  }
 }
 
 /*********************************************/
 /* Write out the GRIB record for Total precipitation: */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = RR_TOT[a][b];
		  i++;
		  }
		 }		 
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(rrtotpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(rrtotpds, array, nxny);
                wrt_grib_msg(output, rrtotpds, rrtotgds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
 
 /* deallocate all fields that are already unnecessary: */

		    for (a = 0; a < nx; a++) {
		       free(NEIGE_[a]);
		       free(PLUIE_[a]);
		       free(GRAUPEL_[a]);
		       free(RR_TOT[a]);
		    }
		    free(NEIGE_);
 		    free(PLUIE_);
		    free(GRAUPEL_);
		    free(RR_TOT);

/* Deallocation done */

 fclose(input);
 fclose(output);

    exit(0);
}



