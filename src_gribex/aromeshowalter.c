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
 * This prog reads T850, T500, RH850 from GRIB and creates a new GRIB record 
 * with snowline
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for SHOWALTER calculation
 *
 */

#define RH 152
#define TMP 11
#define SHOWALTER 179
#define LEVELTYPE 100

#define sqr(x)	((x)*(x))
#define cT 273.15


int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *showpds, *showgds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev;
    float *array, **T850, **T500, **RH850;
    float **showalter2d,xx1,xx2,xx3,xx4;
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

	    if (PDS_PARAM(pds) == TMP && PDS_L_TYPE(pds) == LEVELTYPE && PDS_KPDS7(pds) == 500) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   T500 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       T500[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
              /*  prs = PDS_KPDS7(pds);	/* pressure in hPa */
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  T500[a][b] = array[i]-cT;
		  i++;
		  }
		 }
		 free(array);
	    }
	    else if (PDS_PARAM(pds) == TMP && PDS_L_TYPE(pds) == LEVELTYPE && PDS_KPDS7(pds) == 850) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   T850 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       T850[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
              /*  prs = PDS_KPDS7(pds);	/* pressure in hPa */
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  T850[a][b] = array[i]-cT;
		  i++;
		  }
		 }
		 free(array);
		 
         if ((showpds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure showpds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) showpds[i] = pds[i];
         showpds = PDStool(showpds,P_param(SHOWALTER),P_sfc,P_end);
	 
	 if ((showgds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure showgds\n");
         exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) showgds[i] = gds[i];

		 
	    }
	    
	    else if (PDS_PARAM(pds) == RH && PDS_L_TYPE(pds) == LEVELTYPE && PDS_KPDS7(pds) == 850) {
	    	nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		   RH850 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       RH850[a] = (float *) malloc(ny * sizeof(float));
		    }

                unpk_bds(array, pds, gds, bms, bds, nxny);
              /*  prs = PDS_KPDS7(pds);	/* pressure in hPa */
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  RH850[a][b] = array[i]*100.;
		  i++;
		  }
		 }
		 free(array);
	    }
	    pos += len_grib;
    }   /* loop over all records is done */
    
      
 /* Start the calculation of Showalter Index:  */

    showalter2d = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     showalter2d[a] = (float *) malloc(ny * sizeof(float));
    }
 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
  
   xx1=RH850[a][b];
   xx2=T850[a][b];
   xx3=T500[a][b];
   xx4=-999.;
   showalter_(&xx1,&xx2,&xx3,&xx4);
   /* fprintf(stdout,"%f %f %f %f\n", RH850[a][b],T850[a][b],T500[a][b],xx4); */
   showalter2d[a][b]=xx4;
  }
 }
 
 
 
 /*********************************************/
  
 /* Write out the GRIB record for SHOWALTER INDEX: */
 
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}

                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = showalter2d[a][b];
		  i++;
		  }
		 }		 
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(showpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(showpds, array, nxny);
                wrt_grib_msg(output, showpds, showgds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
 
 /* deallocate all fields that are already unnecessary: */

		    for (a = 0; a < nx; a++) {
		       free(T850[a]);
		       free(T500[a]);
		       free(RH850[a]);
		       free(showalter2d[a]);
		    }
		    free(T850);
 		    free(T500);
		    free(RH850);
		    free(showalter2d);

/* Deallocation done */

 fclose(input);
 fclose(output);

    exit(0);
}




