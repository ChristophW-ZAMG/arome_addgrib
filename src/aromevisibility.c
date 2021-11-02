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
 * This prog reads LWC, T, P from GRIB and creates a new GRIB record 
 * with Visibility at Surface, according to Gultepe et al. 2006
 *
 */

#define PRESSURE 1
#define TEMPERATURE 11
#define LWC 188
#define RELATIVE_HUMI 152
#define VISIBILITY 20
#define LEVELTYPE 105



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


int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *vispds, *visgds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev;
    float *array, **T15, **T50, **P15, **P50, **RH15, **RH50, **LWC15, **LWC50, **VISIB;
    float LWmean, Rmean, vgult, vrel;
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




	    if (PDS_PARAM(pds) == TEMPERATURE && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 15) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   T15 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       T15[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  T15[a][b] = array[i];
		  i++;
		  }
		 }
	 
         if ((vispds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure vispds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) vispds[i] = pds[i];
         vispds = PDStool(vispds,P_param(VISIBILITY),P_end);
	 vispds = PDStool(vispds,P_hgt_gnd(32),P_end);
	 
	 if ((visgds = malloc(GDS_LEN(gds))) == NULL) {
          fprintf(stderr,"malloc failure visgds\n");
          exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) visgds[i] = gds[i];
          free(array);
	 }





	 
	    if (PDS_PARAM(pds) == TEMPERATURE && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 50) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   T50 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       T50[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  T50[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }
	 
	 
	 


	 if (PDS_PARAM(pds) == PRESSURE && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 15) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   P15 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       P15[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  P15[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }
	 
	 if (PDS_PARAM(pds) == PRESSURE && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 50) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   P50 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       P50[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  P50[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }



	 if (PDS_PARAM(pds) == RELATIVE_HUMI && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 15) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   RH15 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       RH15[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  RH15[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }
	 
	 if (PDS_PARAM(pds) == RELATIVE_HUMI && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 50) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   RH50 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       RH50[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  RH50[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }



	 if (PDS_PARAM(pds) == LWC && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 15) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   LWC15 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       LWC15[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  LWC15[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }
	 
	 if (PDS_PARAM(pds) == LWC && PDS_L_TYPE(pds) == LEVELTYPE  && PDS_LEVEL2(pds) == 50) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   LWC50 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       LWC50[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  LWC50[a][b] = array[i];
		  i++;
		  }
		 }
          free(array);
	 }

	 
	 
	    pos += len_grib;
    }   /* loop over all records is done */
    
      
 /* Start calculating Visibility according to Gultepe et al. 2005 */

    VISIB = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     VISIB[a] = (float *) malloc(ny * sizeof(float));
    }
 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
  
 /* 
  if (LWC15[a][b]>0.) {
   printf("%d %d %20.10f\n",a,b,LWC15[a][b]);
  } else if (LWC50[a][b]>0.) {
   printf("%d %d %20.10f\n",a,b,LWC50[a][b]);
  }
  */
   LWmean = ((P15[a][b]/287.04/T15[a][b])*(LWC15[a][b])+(P50[a][b]/287.04/T50[a][b])*(LWC50[a][b]))/2.;
   
   if (LWmean>=9.e-8) {
       vgult=0.0219*pow(LWmean,-0.9603);
   } else {
       vgult=999999.;
   }
   Rmean=min(1.,(RH15[a][b]+RH50[a][b])/2.);
   vrel=67700.*pow((1.-Rmean),(0.67));
   
   VISIB[a][b] = max(10.,min(vgult,vrel));
   
   /*
   printf("%d %d %10.2f %10.2f %15.10f %10.2f\n",a,b,T15[a][b],RH15[a][b],LWC15[a][b]*1000.,P15[a][b]);
   printf("%d %d %10.2f %10.2f %15.10f %10.2f\n",a,b,T50[a][b],RH50[a][b],LWC50[a][b]*1000.,P50[a][b]);
   printf("%d %d %10.2f %10.2f %15.10f\n",a,b,vgult,vrel,VISIB[a][b]);
   */
  }
 }
 
 /*********************************************/
 /* Write out the GRIB record for Visibility: */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = VISIB[a][b];
		  i++;
		  }
		 }		 
		set_BDSMaxBits(24);
                set_BDSMinBits(24);
                bms = mk_BMS(vispds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(vispds, array, nxny);
                wrt_grib_msg(output, vispds, visgds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
 
 /* deallocate all fields that are already unnecessary: */

		    for (a = 0; a < nx; a++) {
		      free(VISIB[a]);
		    }
		    free(VISIB);

/* Deallocation done */

 fclose(input);
 fclose(output);

    exit(0);
}




