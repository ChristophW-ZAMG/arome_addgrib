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
 * Hourly symbol and ww
 */

#define RAD_SOLAR 223
#define LEVELTYPE 1

int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *radsolarpds, *radsolargds;
    FILE *input1, *input2, *output;
    int i, j, nxny, nx, ny, a, b, hr_old, hr_new;
    float *array, **SOLAR_RADIATION;
    float **RAD_SOLAR1;
    float **RAD_SOLAR2;
   

    /* open up all files */

    if (argc != 4) {
	fprintf(stderr, "%s [in gribfile1] [in gribfile2] [out gribfile]\n", argv[0]);
	exit(8);
    }
    if ((input1 = fopen(argv[1],"rb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[1]);
        exit(7);
    }
    if ((input2 = fopen(argv[2],"rb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[2]);
        exit(7);
    }
    if ((output = fopen(argv[3],"wb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[3]);
        exit(7);
    }

    pos = 0;
    for(;;) {   /* loop over all records for input file 1*/

            len_grib = rd_grib_msg(input1, pos, &pds, &gds, &bms, &bds);
            if (len_grib <= 0) break;


	    if (PDS_PARAM(pds) == RAD_SOLAR && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   RAD_SOLAR1 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       RAD_SOLAR1[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  RAD_SOLAR1[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 hr_old=pds[19];
	    }



	     pos += len_grib;
    }   /* loop over all records is done */

   fclose(input1);

   pos = 0;
   for(;;) {   /* loop over all records for input file 2 */

            len_grib = rd_grib_msg(input2, pos, &pds, &gds, &bms, &bds);
            if (len_grib <= 0) break;


	    if (PDS_PARAM(pds) == RAD_SOLAR && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   RAD_SOLAR2 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       RAD_SOLAR2[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  RAD_SOLAR2[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
		 
	 if ((radsolarpds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure radsolarpds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) radsolarpds[i] = pds[i];
	 hr_new=pds[19];
	 if ((radsolargds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure radsolargds\n");
         exit(8);
         }
         
		 
	 
	 /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) radsolargds[i] = gds[i];


	 }

    

	    pos += len_grib;
    }   /* loop over all records is done */

    fclose(input2);



      
 /* Start the de-cumulation of precipitations:  */

    SOLAR_RADIATION = (float **) malloc(nx * sizeof(float*));
    
    for (a = 0; a < nx; a++) {
      SOLAR_RADIATION[a] = (float *) malloc(ny * sizeof(float));
    
    }
 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
   SOLAR_RADIATION[a][b] = RAD_SOLAR2[a][b]-RAD_SOLAR1[a][b];
   if (SOLAR_RADIATION[a][b] < 0.0) SOLAR_RADIATION[a][b]=0.0;
   }
 }
 
 
 for (a = 0; a < nx; a++) {
  free(RAD_SOLAR2[a]);
  free(RAD_SOLAR1[a]);

 }
 free(RAD_SOLAR2);
 free(RAD_SOLAR1);

 
 /*********************************************/
/* Write out the GRIB record for solar radiation: */
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = SOLAR_RADIATION[a][b];
		  i++;
		  }
		 }
		radsolarpds = PDStool(radsolarpds,P_param(RAD_SOLAR),P_end);
		radsolarpds = PDStool(radsolarpds,P_acc_hr(hr_old,radsolarpds[19]),P_end); /* radiation is hourly accumulated */
		radsolarpds = PDStool(radsolarpds,P_used(1),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(radsolarpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(radsolarpds, array, nxny);
                wrt_grib_msg(output, radsolarpds, radsolargds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);		
					



 /* deallocation */

 for (a = 0; a < nx; a++) {
  free(SOLAR_RADIATION[a]);
 }
 free(SOLAR_RADIATION);

/* Deallocation done */

 fclose(output);

 exit(0);
}



