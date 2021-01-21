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

#define U_CLSWIND 33
#define V_CLSWIND 34
#define FF_CODE 32
#define DDD_CODE 31

#define LEVELTYPE 105
#define LEVEL 10

int roundi (float x)
{
  return (int)(floor(x+0.5));
}


int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *windpds, *windgds;
    FILE *input1, *output;
    int i, j, nxny, nx, ny, a, b;
    float *array, **CLS_U, **CLS_V, **CLS_FF, **CLS_DDD;
    
    

    /* open up all files */

    if (argc != 3) {
	fprintf(stderr, "%s [in gribfile] [out gribfile]\n", argv[0]);
	exit(8);
    }
    if ((input1 = fopen(argv[1],"rb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[1]);
        exit(7);
    }
    if ((output = fopen(argv[2],"wb")) == NULL) {
        fprintf(stderr,"could not open file: %s\n", argv[3]);
        exit(7);
    }

    pos = 0;
    for(;;) {   /* loop over all records for input file 1*/

            len_grib = rd_grib_msg(input1, pos, &pds, &gds, &bms, &bds);
            if (len_grib <= 0) break;


	    if (PDS_PARAM(pds) == U_CLSWIND && PDS_L_TYPE(pds) == LEVELTYPE && PDS_LEVEL2(pds) == LEVEL ) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   CLS_U = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       CLS_U[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  CLS_U[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
		 
		
		if ((windpds = malloc(PDS_LEN(pds))) == NULL) {
                fprintf(stderr,"malloc failure windpds\n");
                exit(8);
                }
		
		/* Copy old PDS */
                for (i=0; i<PDS_LEN(pds); i++) windpds[i] = pds[i];
	        		
		
		if ((windgds = malloc(GDS_LEN(gds))) == NULL) {
                fprintf(stderr,"malloc failure windpds\n");
                exit(8);
                }
                
		/* Copy old GDS */
                for (i=0; i<GDS_LEN(gds); i++) windgds[i] = gds[i];
		 
		 
		 
		 
		 
	    }




	    if (PDS_PARAM(pds) == V_CLSWIND  && PDS_L_TYPE(pds) == LEVELTYPE && PDS_LEVEL2(pds) == LEVEL) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   CLS_V = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       CLS_V[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  CLS_V[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }


	    pos += len_grib;
    }   /* loop over all records is done */

   fclose(input1);


      
 /* compute wind speed and direction */

    CLS_FF = (float **) malloc(nx * sizeof(float*));
    CLS_DDD = (float **) malloc(nx * sizeof(float*));
   

    for (a = 0; a < nx; a++) {
     CLS_FF[a] = (float *) malloc(ny * sizeof(float));
     CLS_DDD[a] = (float *) malloc(ny * sizeof(float));
    }


 for (b = 0; b < ny; b++) {
   for (a = 0; a < nx; a++) {
     CLS_FF[a][b] = sqrt(CLS_U[a][b]*CLS_U[a][b]+CLS_V[a][b]*CLS_V[a][b]);
   
    
     if(CLS_FF[a][b]<0.01) { 	
        CLS_DDD[a][b]=0.0;
       }
     else {
        
       CLS_DDD[a][b]=acos((-1.*CLS_V[a][b])/CLS_FF[a][b])*180.0/3.1416;
       if (CLS_U[a][b]>=0.0) 	CLS_DDD[a][b]=360.-CLS_DDD[a][b];
       if(CLS_DDD[a][b]>360.0)	CLS_DDD[a][b]=CLS_DDD[a][b]-360.;
       if(CLS_DDD[a][b]<0.0)	CLS_DDD[a][b]=360.-CLS_DDD[a][b];
       if (a<50 && b<50 ) fprintf(stdout,"%f %f %f %f\n",CLS_U[a][b],CLS_V[a][b],CLS_FF[a][b],CLS_DDD[a][b]); 
      
     
     
     }
   }  
 }
  
 
 
 for (a = 0; a < nx; a++) {
  free(CLS_U[a]);
  free(CLS_V[a]);
  
 }
 free(CLS_U);
 free(CLS_V);
 
 
 /*********************************************/
 /* Write out the GRIB record for ff */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = CLS_FF[a][b];
		  i++;
		  }
		 }
		windpds = PDStool(windpds,P_param(FF_CODE),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(windpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(windpds, array, nxny);
                wrt_grib_msg(output, windpds, windgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);



/* Write out the GRIB record for ddd: */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = roundi(CLS_DDD[a][b])*1.0;
		  i++;
		  }
		 }
		windpds = PDStool(windpds,P_param(DDD_CODE),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(windpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(windpds, array, nxny);
                wrt_grib_msg(output, windpds, windgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);
		
	

 
 /* deallocation */

 for (a = 0; a < nx; a++) {
  free(CLS_DDD[a]);
  free(CLS_FF[a]);
 }
 free(CLS_DDD);
 free(CLS_FF);
 
/* Deallocation done */

 fclose(output);

 exit(0);
}





