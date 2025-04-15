#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>

#include "gribw.h"
#include "pds4.h"
#include "gds.h"
#include "pdstool.h"


/*
 * This prog reads T and PHI from GRIB and creates GRIB records 
 * with T in different height niveaus above msl.
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for T calculation for different height niveaus above msl
 *
 */

#define NLEV 23
#define nlev NLEV
#define HGT 6
#define TT 11
#define LEVELTYPE 100
#define NLEVh 8
#define sqr(x)	((x)*(x))
#define cT 273.15

extern void vertintpollinextra_(float *, float *, int *, float *, float *);

float pniveau[NLEV]={100.,150.,200.,300.,400.,500.,600.,650.,700.,750.,800.,
              825.,850.,875.,900.,910.,925.,940.,950.,960.,975.,990.,1000.};

float hniveau[NLEVh]={3000.,2500.,2000.,1500.,1000.,800.,700.,500.};

int prs2levcount (double prs) {
int levi;
		if (prs == 100) levi=22;
	        if (prs == 150) levi=21;
	        if (prs == 200) levi=20;
	        if (prs == 300) levi=19;
	        if (prs == 400) levi=18;
	        if (prs == 500) levi=17;
	        if (prs == 600) levi=16;
	        if (prs == 650) levi=15;
	        if (prs == 700) levi=14;
	        if (prs == 750) levi=13;
	        if (prs == 800) levi=12;
	        if (prs == 825) levi=11;
	        if (prs == 850) levi=10;
	        if (prs == 875) levi=9;
	        if (prs == 900) levi=8;
		if (prs == 910) levi=7;
	        if (prs == 925) levi=6;
		if (prs == 940) levi=5;
	        if (prs == 950) levi=4;
		if (prs == 960) levi=3;
	        if (prs == 975) levi=2;
		if (prs == 990) levi=1;
	        if (prs == 1000) levi=0;
return levi;
}

int main(int argc, char **argv) {

    long int len_grib, pos = 0;
    unsigned char *pds, *gds, *bms, *bds, *ttpds, *ttgds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev, ilev_height;
    float *array, ***TT_arr3d, ***HGT_arr3d;
    float **TTm, *tthelpf, *hgthelpf, val, height_search;
    double prs;
    int TT_alloci, HGT_alloci, nlev_tmp;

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

    TT_alloci = 0;
    HGT_alloci = 0;

    pos = 0;
    for(;;) {   /* loop over all records */

            len_grib = rd_grib_msg(input, pos, &pds, &gds, &bms, &bds);
            if (len_grib <= 0) break;

	    if (PDS_PARAM(pds) == TT && PDS_L_TYPE(pds) == LEVELTYPE ) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		if (TT_alloci == 0) {
		   TT_arr3d = (float ***) malloc(NLEV * sizeof(float**));
		    for (ilev = 0; ilev < NLEV; ilev++) {
		     TT_arr3d[ilev] = (float **) malloc(nx * sizeof(float*));
		      for (a = 0; a < nx; a++) {
		       TT_arr3d[ilev][a] = (float *) malloc(ny * sizeof(float));
		      }
		    }
		    TT_alloci = 1;
		 }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
                prs = PDS_KPDS7(pds);	/* pressure in hPa */
		ilev=prs2levcount(prs); /* prs --> index, eg.: 1000hPa = index 0, etc...*/
		
		i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  TT_arr3d[ilev][a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
		 		
         if ((ttpds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure snowpds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) ttpds[i] = pds[i];
         /* ttpds = PDStool(ttpds,P_end); */
	 
	 if ((ttgds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure snowgds\n");
         exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) ttgds[i] = gds[i];
	    }
	    else if (PDS_PARAM(pds) == HGT && PDS_L_TYPE(pds) == LEVELTYPE ) {
	    	nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		if (HGT_alloci == 0) {
		    HGT_arr3d = (float ***) malloc(NLEV * sizeof(float**));
		    for (ilev = 0; ilev < NLEV; ilev++) {
		     HGT_arr3d[ilev] = (float **) malloc(nx * sizeof(float*));
		      for (a = 0; a < nx; a++) {
		       HGT_arr3d[ilev][a] = (float *) malloc(ny * sizeof(float));
		      }
		    }
		    HGT_alloci = 1;
		 }
		    
                unpk_bds(array, pds, gds, bms, bds, nxny);
                prs = PDS_KPDS7(pds);	/* pressure in hPa */
		ilev=prs2levcount(prs); /* prs --> index, eg.: 1000hPa = index 0, etc...*/
		
		i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  HGT_arr3d[ilev][a][b] = array[i]*(1./9.81);
		  i++;
		  }
		 }
		free(array);
	    }
	    pos += len_grib;
    }   /* loop over all records is done */
    
      
      
/* Now start the calculation of some temperatures on height levels:*/

    for (ilev_height = 0; ilev_height < NLEVh; ilev_height++) {
    
    TTm = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     TTm[a] = (float *) malloc(ny * sizeof(float));
     }
      tthelpf = (float *) malloc(NLEV * sizeof(float));
	if (tthelpf == NULL) {
	 fprintf(stderr,"memory allocation failed\n");
	 exit(8);
	}
      hgthelpf = (float *) malloc(NLEV * sizeof(float));
	if (hgthelpf == NULL) {
	 fprintf(stderr,"memory allocation failed\n");
	 exit(8);
	}

     nlev_tmp = NLEV;
     for (a = 0; a < nx; a++) {
      for (b = 0; b < ny; b++) {
       for (ilev = 0; ilev < NLEV; ilev++) {
        tthelpf[ilev] = TT_arr3d[ilev][a][b];
	hgthelpf[ilev] = HGT_arr3d[ilev][a][b];
       }
       height_search = hniveau[ilev_height];
       vertintpollinextra_(hgthelpf,tthelpf,&nlev_tmp,&height_search,&val);
       TTm[a][b]=val;
      }
     }

 /*********************************************/

 /* Write out the GRIB record: */
 
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}

                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = TTm[a][b] ;
		  i++;
		  }
		 }
		
		ttpds = PDStool(ttpds,P_hgt_msl(height_search),P_end); 
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(ttpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(ttpds, array, nxny);
                wrt_grib_msg(output, ttpds, ttgds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
		
 /* deallocate all fields that are already unnecessary: */
                free(tthelpf);
		free(hgthelpf);
		for (a = 0; a < nx; a++) {
		 free(TTm[a]);
		}
		free(TTm);
 
 
    } /*  loop over hniveau done */
 
 
		    for (ilev = 0; ilev < NLEV; ilev++) {
		      for (a = 0; a < nx; a++) {
		       free(TT_arr3d[ilev][a]);
		       free(HGT_arr3d[ilev][a]);
		      }
		      free(TT_arr3d[ilev]);
		      free(HGT_arr3d[ilev]);
		    }
		    free(TT_arr3d);
 		    free(HGT_arr3d);
		    
/* Deallocation done */

 fclose(input);
 fclose(output);

    exit(0);
}




