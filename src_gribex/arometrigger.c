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
 * This prog reads T, RH, PHI, topo from GRIB and creates a new GRIB record 
 * with Trigger-Temperature (Ausloesetemperatur)
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for Ttrigger
 *
 */

#define NLEV 23
#define nlev NLEV
#define PRESSURE 1
#define HGT 6
#define RH 152
#define TMP 11
#define TOPO 176
#define TTRIG 180
#define LEVELTYPE 100

#define cT 273.15

float L=2.5e6;
float cp=1005.;
float eps=0.622;
float aes=17.27;		
float bes=35.86;		
float e0=610.8; 
float R_=287.04;

float pniveau[NLEV]={100.,150.,200.,300.,400.,500.,600.,650.,700.,750.,800.,
              825.,850.,875.,900.,910.,925.,940.,950.,960.,975.,990.,1000.};


float es (float T)      /* T in K; es in Pa */
{
	return e0*exp(aes*(T-cT)/(T-bes));
}

float Tw (float p, float T, float rh)
{
  float r,rs,twet,dtwet=0.1,err;  

  r=rh*eps*es(T)/p;
  twet=T;
  rs=eps*es(T)/p;
  err=(L/cp)*(rs-r)-(T-twet);
  while (err>0.2) {
  twet=twet-dtwet;
  rs=eps*es(twet)/p;
  err=(L/cp)*(rs-r)-(T-twet);
  }
  return twet;
}


int prs2levcount (double prs) {
int levi;
		if (prs == 100) levi=0;
	        if (prs == 150) levi=1;
	        if (prs == 200) levi=2;
	        if (prs == 300) levi=3;
	        if (prs == 400) levi=4;
	        if (prs == 500) levi=5;
	        if (prs == 600) levi=6;
	        if (prs == 650) levi=7;
	        if (prs == 700) levi=8;
	        if (prs == 750) levi=9;
	        if (prs == 800) levi=10;
	        if (prs == 825) levi=11;
	        if (prs == 850) levi=12;
	        if (prs == 875) levi=13;
	        if (prs == 900) levi=14;
		if (prs == 910) levi=15;
	        if (prs == 925) levi=16;
		if (prs == 940) levi=17;
	        if (prs == 950) levi=18;
		if (prs == 960) levi=19;
	        if (prs == 975) levi=20;
		if (prs == 990) levi=21;
	        if (prs == 1000) levi=22;
return levi;
}

int prs2levcount2 (double prs) {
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
    unsigned char *pds, *gds, *bms, *bds, *ttriggerpds, *ttriggergds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev;
    float *array, ***T_arr3d, ***TD_arr3d, ***HGT_arr3d, ***RH_arr3d, **topo_arr2d, **psurf_arr2d;
    float **Tausl_arr2d;
    double prs;
    int T_alloci, TD_alloci, HGT_alloci, RH_alloci, topo_alloci, psurf_alloci, sectionumspeichern;

/* These are definitions for convective temperature */
  float h1es,h2es,ps,tds,pws,pws2,qs,ttaus,ppaus,qstt,qstt2;
  int levstart;
/********************************************/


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

    T_alloci = 0;
    TD_alloci = 0;
    HGT_alloci = 0;
    RH_alloci = 0;
    topo_alloci = 0;
    psurf_alloci = 0;
    sectionumspeichern = 0;
    
    pos = 0;
    for(;;) {   /* loop over all records */

            len_grib = rd_grib_msg(input, pos, &pds, &gds, &bms, &bds);
            if (len_grib <= 0) break;

	    if (PDS_PARAM(pds) == TMP && PDS_L_TYPE(pds) == LEVELTYPE ) {
		nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		
		if (T_alloci == 0) {
		   T_arr3d = (float ***) malloc(NLEV * sizeof(float**));
		    for (ilev = 0; ilev < NLEV; ilev++) {
		     T_arr3d[ilev] = (float **) malloc(nx * sizeof(float*));
		      for (a = 0; a < nx; a++) {
		       T_arr3d[ilev][a] = (float *) malloc(ny * sizeof(float));
		      }
		    }
		    T_alloci = 1;
		 }
		 
                unpk_bds(array, pds, gds, bms, bds, nxny);
                prs = PDS_KPDS7(pds);	/* pressure in hPa */
		ilev=prs2levcount(prs); /* prs --> index, eg.: 1000hPa = index 0, etc...*/
		
		i=0;
		 for (b = 0; b < ny; b++) {
		  for (a = 0; a < nx; a++) {
		  T_arr3d[ilev][a][b] = array[i];
		  i++;
		  }
		 }
		 free(array);
		 
		 
	if (sectionumspeichern == 0) {
         if ((ttriggerpds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure ttriggerpds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) ttriggerpds[i] = pds[i];
         ttriggerpds = PDStool(ttriggerpds,P_param(TTRIG),P_sfc,P_end);
	 
	 if ((ttriggergds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure ttriggergds\n");
         exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) ttriggergds[i] = gds[i];
         sectionumspeichern = 1;
	}
	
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
	    
	    else if (PDS_PARAM(pds) == RH && PDS_L_TYPE(pds) == LEVELTYPE ) {
	    	nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		if (RH_alloci == 0) {
		    RH_arr3d = (float ***) malloc(NLEV * sizeof(float**));
		    for (ilev = 0; ilev < NLEV; ilev++) {
		     RH_arr3d[ilev] = (float **) malloc(nx * sizeof(float*));
		      for (a = 0; a < nx; a++) {
		       RH_arr3d[ilev][a] = (float *) malloc(ny * sizeof(float));
		      }
		    }
		    RH_alloci = 1;
		 }
		if (TD_alloci == 0) {
		    TD_arr3d = (float ***) malloc(NLEV * sizeof(float**));
		    for (ilev = 0; ilev < NLEV; ilev++) {
		     TD_arr3d[ilev] = (float **) malloc(nx * sizeof(float*));
		      for (a = 0; a < nx; a++) {
		       TD_arr3d[ilev][a] = (float *) malloc(ny * sizeof(float));
		      }
		    }
		    TD_alloci = 1;
		 }

                unpk_bds(array, pds, gds, bms, bds, nxny);
                prs = PDS_KPDS7(pds);	/* pressure in hPa */
		ilev=prs2levcount(prs); /* prs --> index, eg.: 1000hPa = index 0, etc...*/
		
		i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  RH_arr3d[ilev][a][b] = array[i];
		  if (RH_arr3d[ilev][a][b] < 0.01) RH_arr3d[ilev][a][b]=0.01;
		  h1es=(T_arr3d[ilev][a][b]-bes)*log(RH_arr3d[ilev][a][b]);
		  h2es=bes-T_arr3d[ilev][a][b];
		  TD_arr3d[ilev][a][b]=(bes*h1es+aes*T_arr3d[ilev][a][b]*h2es)/(h1es+aes*h2es);
		  i++;
		  }
		 }
		free(array);
	    }
	    
	    else if (PDS_PARAM(pds) == TOPO) {
	    	nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		if (topo_alloci == 0) {
		    topo_arr2d = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		     topo_arr2d[a] = (float *) malloc(ny * sizeof(float));
		    }
		    topo_alloci = 1;
		}
		    
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  topo_arr2d[a][b] = array[i]*(1./9.81);
		  i++;
		  }
		 }
		 free(array);
	    }
	   
	    else if (PDS_PARAM(pds) == PRESSURE && PDS_L_TYPE(pds) == 1) { /* Surface Pressure */
	    	nxny = get_nxny(pds, gds, bms, bds);
		nx = GDS_LatLon_nx(gds);
		ny = GDS_LatLon_ny(gds);
		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}
		if (psurf_alloci == 0) {
		    psurf_arr2d = (float **) malloc(nx * sizeof(float*));
		    for (a = 0; a < nx; a++) {
		     psurf_arr2d[a] = (float *) malloc(ny * sizeof(float));
		    }
		    psurf_alloci = 1;
		}
		    
                unpk_bds(array, pds, gds, bms, bds, nxny);
		
		i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  psurf_arr2d[a][b] = array[i]/100.;
		  i++;
		  }
		 }
		 free(array);
	    }
	    
	    pos += len_grib;
    }   /* loop over all records is done */
    
      
      printf("T3: level 1 %f \n", T_arr3d[1][310][13]);
      printf("T3: level 20 %f \n", T_arr3d[20][310][13]);
      printf("HGT3: level 1 %f \n", HGT_arr3d[1][310][13]);
      printf("HGT3: level 20 %f \n", HGT_arr3d[20][310][13]);
      printf("RH3: level 1 %f \n", RH_arr3d[1][310][13]);
      printf("RH3: level 20 %f \n", RH_arr3d[20][310][13]);
      printf("P level 1 %f \n", pniveau[1]);
      printf("P level 20 %f \n", pniveau[20]);
      
 /* Now start the calculation of Convective Temperature ( = Ausloesetemperatur) */
    Tausl_arr2d = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     Tausl_arr2d[a] = (float *) malloc(ny * sizeof(float));
     }
  for (b=13; b<14; b++) {
   for (a=310; a<312; a++) {

//  for (a=0; a<nx; a++) {
//   for (b=0; b<ny; b++) {

    tds=TD_arr3d[nlev-1][a][b];
    ps=pniveau[nlev-1]*100.;
    levstart=nlev-1;
    
    for (ilev=nlev-1; ilev>0; ilev--) {
     if (topo_arr2d[a][b] > HGT_arr3d[ilev][a][b]) {
      printf("---- TOPT > HGT\n");
      printf("a b %d %d\n", a, b);
      printf("TOPO %f \n", topo_arr2d[a][b]);
      printf("HGT %f \n", HGT_arr3d[nlev][a][b]);
      tds=exp((log(TD_arr3d[ilev][a][b])-log(TD_arr3d[ilev-1][a][b]))/(HGT_arr3d[ilev][a][b]-HGT_arr3d[ilev-1][a][b])*(topo_arr2d[a][b]-HGT_arr3d[ilev-1][a][b]))*(TD_arr3d[ilev-1][a][b]);
      ps=exp((log(pniveau[ilev]*100.)-log(pniveau[ilev-1]*100.))/(HGT_arr3d[ilev][a][b]-HGT_arr3d[ilev-1][a][b])*(topo_arr2d[a][b]-HGT_arr3d[ilev-1][a][b]))*(pniveau[ilev-1]*100);
      levstart=ilev;
     }
    }
        
    pws=es(tds);
    qs=eps*pws/(ps-pws);
    ttaus=TD_arr3d[levstart][a][b];

    for (ilev=levstart; ilev>0; ilev--) {
     pws=es(T_arr3d[ilev][a][b]);
     qstt=eps*pws/(pniveau[ilev]*100.-pws);
     pws2=es(T_arr3d[ilev-1][a][b]);
     qstt2=eps*pws2/(pniveau[ilev-1]*100.-pws2);
     if (qstt >= qs) {
      ttaus=exp((log(T_arr3d[ilev][a][b])-log(T_arr3d[ilev-1][a][b]))/(qstt-qstt2)*(qs-qstt2))*T_arr3d[ilev-1][a][b];
      ppaus=exp((log(pniveau[ilev]*100)-log(pniveau[ilev-1]*100))/(qstt-qstt2)*(qs-qstt2))*pniveau[ilev-1]*100.;
     
      printf("*********************\n");
      printf("a b %d %d\n", a, b);
      printf("T3D %f \n", TD_arr3d[ilev][a][b]);
      printf("ppaus %f\n", ppaus);
      printf("pniveau %f %f\n", pniveau[ilev], pniveau[ilev-1]);
      printf("qs qstt qstt2 %f %f %f\n", qs, qstt, qstt2);
      printf("pws %f\n", pws);
      printf("lev %d\n", ilev);
      
     }
    }
    Tausl_arr2d[a][b]=ttaus*(pow((psurf_arr2d[a][b]*100./ppaus),(R_/cp)));
   /* printf("%d %d %f\n",a,b,Tausl_arr2d[a][b]); */
   }
  }
  printf(" %f\n",Tausl_arr2d[50][50]);

 /* Write out the GRIB record for Trigger - Temperature: */
 
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}

                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = Tausl_arr2d[a][b] ;
		  i++;
		  }
		 }		 
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(ttriggerpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(ttriggerpds, array, nxny);
                wrt_grib_msg(output, ttriggerpds, ttriggergds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
 
 /* deallocate all fields that are already unnecessary: */
		    for (ilev = 0; ilev < NLEV; ilev++) {
		      for (a = 0; a < nx; a++) {
		       free(T_arr3d[ilev][a]);
		       free(HGT_arr3d[ilev][a]);
		       free(RH_arr3d[ilev][a]);
		       free(TD_arr3d[ilev][a]);
		      }
		      free(T_arr3d[ilev]);
		      free(HGT_arr3d[ilev]);
		      free(RH_arr3d[ilev]);
		      free(TD_arr3d[ilev]);
		    }
		    free(T_arr3d);
 		    free(HGT_arr3d);
		    free(RH_arr3d);
		    free(TD_arr3d);
		    for (a = 0; a < nx; a++) {
		     free(topo_arr2d[a]);
		     free(psurf_arr2d[a]);
		     free(Tausl_arr2d[a]);
		    }
		    free(topo_arr2d);
		    free(psurf_arr2d);
		    free(Tausl_arr2d);

/* Deallocation done */

 fclose(input);
 fclose(output);

    exit(0);
}




