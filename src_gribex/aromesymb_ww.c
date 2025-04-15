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

#define ACCNEIGE 197
#define ACCPLUIE 198
#define ACCGRAUPEL 199
#define SHOWALTER 179
#define TOTAL_CLOUDINESS 171
#define SYMBOL_CODE 243
#define WW_CODE 244
#define TOTPREC_CODE 61
#define LIQPREC_CODE 186
#define SOLPREC_CODE 170

#define LEVELTYPE 1

int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *rrtotpds, *rrtotgds;
    FILE *input1, *input2, *output;
    int i, j, nxny, nx, ny, a, b, hr_old, hr_new;
    float *array, **LIQUID_PRECIP, **SOLID_PRECIP, **TOTAL_PRECIP;
    float **PREC_PLUIE1, **PREC_NEIGE1, **PREC_GRAUPEL1;
    float **PREC_PLUIE2, **PREC_NEIGE2, **PREC_GRAUPEL2;
    float **SHOWI, **TCC, **SYMB, **WW;
    float loc_prec,loc_sn,loc_swi,loc_tcc;
    int loc_tincr,loc_symb,loc_ww;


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


	    if (PDS_PARAM(pds) == ACCPLUIE && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PREC_PLUIE1 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PREC_PLUIE1[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  PREC_PLUIE1[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }




	    if (PDS_PARAM(pds) == ACCNEIGE && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PREC_NEIGE1 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PREC_NEIGE1[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  PREC_NEIGE1[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }


	    if (PDS_PARAM(pds) == ACCGRAUPEL && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PREC_GRAUPEL1 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PREC_GRAUPEL1[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
                    if (array[i] < 999.) {
		      PREC_GRAUPEL1[a][b] = array[i];
                    } else {
		      PREC_GRAUPEL1[a][b] = 0.;
                    }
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


	    if (PDS_PARAM(pds) == ACCPLUIE && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PREC_PLUIE2 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PREC_PLUIE2[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  PREC_PLUIE2[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
		 
	    }
	    
	    
	    
	 
	    if (PDS_PARAM(pds) == ACCNEIGE && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PREC_NEIGE2 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PREC_NEIGE2[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  PREC_NEIGE2[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }


	    if (PDS_PARAM(pds) == ACCGRAUPEL && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   PREC_GRAUPEL2 = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       PREC_GRAUPEL2[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
                    if (array[i] < 999.) {
		      PREC_GRAUPEL2[a][b] = array[i];
                    } else {
		      PREC_GRAUPEL2[a][b] = 0.;
                    }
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
	 hr_new=pds[19];
	 if ((rrtotgds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure rrtotgds\n");
         exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) rrtotgds[i] = gds[i];


	    }
	    


	    if (PDS_PARAM(pds) == SHOWALTER && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   SHOWI = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       SHOWI[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  SHOWI[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
	    }


	    if (PDS_PARAM(pds) == TOTAL_CLOUDINESS && PDS_L_TYPE(pds) == LEVELTYPE) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		   TCC = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		       TCC[a] = (float *) malloc(ny * sizeof(float));
		    }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		 i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  TCC[a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
				 
		 
	    }

	    

	    pos += len_grib;
    }   /* loop over all records is done */

    fclose(input2);



      
 /* Start the de-cumulation of precipitations:  */

    LIQUID_PRECIP = (float **) malloc(nx * sizeof(float*));
    SOLID_PRECIP = (float **) malloc(nx * sizeof(float*));
    TOTAL_PRECIP = (float **) malloc(nx * sizeof(float*));
    SYMB = (float **) malloc(nx * sizeof(float*));
    WW = (float **) malloc(nx * sizeof(float*));

    for (a = 0; a < nx; a++) {
     LIQUID_PRECIP[a] = (float *) malloc(ny * sizeof(float));
     SOLID_PRECIP[a] = (float *) malloc(ny * sizeof(float));
     TOTAL_PRECIP[a] = (float *) malloc(ny * sizeof(float));
     SYMB[a] = (float *) malloc(ny * sizeof(float));
     WW[a] = (float *) malloc(ny * sizeof(float));
    }
 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
   LIQUID_PRECIP[a][b] = PREC_PLUIE2[a][b]-PREC_PLUIE1[a][b];
   SOLID_PRECIP[a][b] = (PREC_NEIGE2[a][b]+PREC_GRAUPEL2[a][b])-(PREC_NEIGE1[a][b]+PREC_GRAUPEL1[a][b]);
   TOTAL_PRECIP[a][b] = LIQUID_PRECIP[a][b] + SOLID_PRECIP[a][b];
   if (LIQUID_PRECIP[a][b] < 0.0) LIQUID_PRECIP[a][b]=0.0;
   if (SOLID_PRECIP[a][b] < 0.0) SOLID_PRECIP[a][b]=0.0;
   if (TOTAL_PRECIP[a][b] < 0.0) TOTAL_PRECIP[a][b]=0.0;
  /* fprintf(stdout,"%f %f\n", LIQUID_PRECIP[a][b],SOLID_PRECIP[a][b]); */
  }
 }
 
 
 for (a = 0; a < nx; a++) {
  free(PREC_PLUIE1[a]);
  free(PREC_NEIGE1[a]);
  free(PREC_GRAUPEL1[a]);
  free(PREC_PLUIE2[a]);
  free(PREC_NEIGE2[a]);
  free(PREC_GRAUPEL2[a]);
 
 }
 free(PREC_PLUIE1);
 free(PREC_NEIGE1);
 free(PREC_GRAUPEL1);
 free(PREC_PLUIE2);
 free(PREC_NEIGE2);
 free(PREC_GRAUPEL2);

 for (b = 0; b < ny; b++) {
  for (a = 0; a < nx; a++) {
    loc_prec=TOTAL_PRECIP[a][b];
    loc_sn=SOLID_PRECIP[a][b];
    loc_swi=SHOWI[a][b];
    loc_tcc=TCC[a][b]*100.;
    loc_tincr=1;
    make_symbol_and_ww_(&loc_prec,&loc_sn,&loc_swi,&loc_tcc,&loc_tincr,&loc_symb,&loc_ww);
    SYMB[a][b]=loc_symb*1.;
    WW[a][b]=loc_ww*1.;
   }
 }
 
 for (a = 0; a < nx; a++) {
 // free(TOTAL_PRECIP[a]);
 // free(SOLID_PRECIP[a]);
 // free(LIQUID_PRECIP[a]);
  free(SHOWI[a]);
  free(TCC[a]);
 }
// free(TOTAL_PRECIP);
// free(SOLID_PRECIP);
// free(LIQUID_PRECIP);
 free(SHOWI);
 free(TCC);
 
 /*********************************************/
 /* Write out the GRIB record for Symbol: */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = SYMB[a][b];
		  i++;
		  }
		 }
		rrtotpds = PDStool(rrtotpds,P_param(SYMBOL_CODE),P_end);
		rrtotpds = PDStool(rrtotpds,P_fcst_hr(hr_new),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(rrtotpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(rrtotpds, array, nxny);
                wrt_grib_msg(output, rrtotpds, rrtotgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);



/* Write out the GRIB record for WW: */
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = WW[a][b];
		  i++;
		  }
		 }
		rrtotpds = PDStool(rrtotpds,P_param(WW_CODE),P_end);
		rrtotpds = PDStool(rrtotpds,P_fcst_hr(hr_new),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(rrtotpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(rrtotpds, array, nxny);
                wrt_grib_msg(output, rrtotpds, rrtotgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);
		
/* Write out the GRIB record for total precipitation: */
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = TOTAL_PRECIP[a][b];
		  i++;
		  }
		 }
		rrtotpds = PDStool(rrtotpds,P_param(TOTPREC_CODE),P_end);
		rrtotpds = PDStool(rrtotpds,P_acc_hr(hr_old,hr_new),P_end); /* RR is hourly accumulated */
		rrtotpds = PDStool(rrtotpds,P_used(1),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(rrtotpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(rrtotpds, array, nxny);
                wrt_grib_msg(output, rrtotpds, rrtotgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);
		
/* Write out the GRIB record for solid precipitation: */
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = SOLID_PRECIP[a][b];
		  i++;
		  }
		 }
		rrtotpds = PDStool(rrtotpds,P_param(SOLPREC_CODE),P_end);
                rrtotpds = PDStool(rrtotpds,P_acc_hr(hr_old,rrtotpds[19]),P_end); /* RR is hourly accumulated */
		rrtotpds = PDStool(rrtotpds,P_used(1),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(rrtotpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(rrtotpds, array, nxny);
                wrt_grib_msg(output, rrtotpds, rrtotgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);	
		
/* Write out the GRIB record for liquid precipitation: */
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = LIQUID_PRECIP[a][b];
		  i++;
		  }
		 }
		rrtotpds = PDStool(rrtotpds,P_param(LIQPREC_CODE),P_end);
		rrtotpds = PDStool(rrtotpds,P_acc_hr(hr_old,rrtotpds[19]),P_end); /* RR is hourly accumulated */
		rrtotpds = PDStool(rrtotpds,P_used(1),P_end);
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(rrtotpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(rrtotpds, array, nxny);
                wrt_grib_msg(output, rrtotpds, rrtotgds, bms, bds);
	        if (bds) free(bds);
	        if (bms) free(bms);
		if (array) free(array);		
					
		
		

 
 /* deallocation */

 for (a = 0; a < nx; a++) {
  free(SYMB[a]);
  free(WW[a]);
  free(TOTAL_PRECIP[a]);
  free(SOLID_PRECIP[a]);
  free(LIQUID_PRECIP[a]);
 }
 free(SYMB);
 free(WW);
 free(TOTAL_PRECIP);
 free(SOLID_PRECIP);
 free(LIQUID_PRECIP);

/* Deallocation done */

 fclose(output);

 exit(0);
}



