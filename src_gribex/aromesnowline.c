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
 * with snowline
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for snowline calculation
 *
 */

#define NLEV 23
#define nlev NLEV
#define HGT 6
#define RH 152
#define TMP 11
#define TOPO 176
#define SNWL 178
#define LEVELTYPE 100

#define sqr(x)	((x)*(x))
#define cT 273.15

float L=2.5e6;
float cp=1005.;
float eps=0.622;
float a=17.27;		
float b=35.86;		
float e0=610.8; 
float Twb_crit=1.5+cT; /* Kelvin */
float T_crit=3.+cT;   /* Kelvin */

float pniveau[NLEV]={100.,150.,200.,300.,400.,500.,600.,650.,700.,750.,800.,
              825.,850.,875.,900.,910.,925.,940.,950.,960.,975.,990.,1000.};

float es (float T)      /* T in K; es in Pa */
{
	return e0*exp(a*(T-cT)/(T-b));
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
    unsigned char *pds, *gds, *bms, *bds, *snowpds, *snowgds;
    FILE *input, *output;
    int i, j, nxny, nx, ny, a, b, ilev;
    float *array, ***T_arr3d, ***HGT_arr3d, ***RH_arr3d, **topo_arr2d;
    float **zsnow_arr2d;
    double prs;
    int T_alloci, HGT_alloci, RH_alloci, topo_alloci;

/* These are definitions for find_snow */
  int ittt,itwb,ilev0;
  float t1,t2,twb1,twb2,t_test,twb_test,zsnowt,zsnowtwb,zsnow_;
  float gam=0.006; 
  
/* These are definitions for smooth_snow */
  int i1,i2,j1,j2,ii,jj,di=2,dj=2;
  float sum,wsum,wgt,**zsnowm;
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
    HGT_alloci = 0;
    RH_alloci = 0;
    topo_alloci = 0;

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
		    
                unpk_bds(array, pds, gds, bms, bds, nxny);
                prs = PDS_KPDS7(pds);	/* pressure in hPa */
		ilev=prs2levcount(prs); /* prs --> index, eg.: 1000hPa = index 0, etc...*/
		
		i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  RH_arr3d[ilev][a][b] = array[i]*100.;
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
		 
         if ((snowpds = malloc(PDS_LEN(pds))) == NULL) {
         fprintf(stderr,"malloc failure snowpds\n");
         exit(8);
         }
         /* Copy old PDS */
         for (i=0; i<PDS_LEN(pds); i++) snowpds[i] = pds[i];
         snowpds = PDStool(snowpds,P_param(SNWL),P_sfc,P_end);
	 
	 if ((snowgds = malloc(GDS_LEN(gds))) == NULL) {
         fprintf(stderr,"malloc failure snowgds\n");
         exit(8);
         }
         /* Copy old GDS */
         for (i=0; i<GDS_LEN(gds); i++) snowgds[i] = gds[i];
		 
	 }
	    pos += len_grib;
    }   /* loop over all records is done */
 
      
      
 /* Now start the calculation of snowline according to Steinacker (Tw=1C, T=3C) */
    zsnow_arr2d = (float **) malloc(nx * sizeof(float*));
    zsnowm = (float **) malloc(nx * sizeof(float*));
    for (a = 0; a < nx; a++) {
     zsnow_arr2d[a] = (float *) malloc(ny * sizeof(float));
     zsnowm[a] = (float *) malloc(ny * sizeof(float));
     }


 /* This is the original find_snow subroutine:*/
  for (i=200; i<202; i++) {
   for (j=200; j<202; j++) {
   ittt=0;
   itwb=0;
   ilev=nlev-1;
   printf("============== \n");
   printf("topo %f \n", topo_arr2d[i][j]);
   while (T_arr3d[ilev][i][j]<Twb_crit&&ilev>0&&HGT_arr3d[ilev][i][j]>topo_arr2d[i][j]) 
   {ilev--;
   printf("Temp  %f \n", T_arr3d[ilev][i][j]);
   printf("HGT  %f \n", HGT_arr3d[ilev][i][j]);
   printf("pniveau  %f \n", pniveau[nlev-1-ilev]);
   }  
  ilev++;
  do {
    ilev--;
    t_test=T_arr3d[ilev][i][j];
    twb_test=Tw(1e2*pniveau[nlev-1-ilev],T_arr3d[ilev][i][j],0.01*RH_arr3d[ilev][i][j]);
  } while (t_test<T_crit&&twb_test<Twb_crit&&ilev>0&&HGT_arr3d[ilev][i][j]>topo_arr2d[i][j]);  
  ilev0=ilev;
  if (t_test>=T_crit) {
    t1=T_arr3d[ilev][i][j];
    t2=T_arr3d[ilev+1][i][j];
    if (t1!=t2) zsnowt=HGT_arr3d[ilev][i][j]+(HGT_arr3d[ilev+1][i][j]-HGT_arr3d[ilev][i][j])*(T_crit-t1)/(t2-t1);
    else zsnowt=HGT_arr3d[ilev][i][j];
    ittt=1;
  } else {
    if (twb_test>=Twb_crit) {
      twb1=Tw(1e2*pniveau[nlev-1-ilev],T_arr3d[ilev][i][j],0.01*RH_arr3d[ilev][i][j]);
      twb2=Tw(1e2*pniveau[nlev-1-(ilev+1)],T_arr3d[ilev+1][i][j],0.01*RH_arr3d[ilev+1][i][j]);
      if (twb1!=twb2) zsnowtwb=HGT_arr3d[ilev][i][j]+(HGT_arr3d[ilev+1][i][j]-HGT_arr3d[ilev][i][j])*(Twb_crit-twb1)/(twb2-twb1);
      else zsnowtwb=HGT_arr3d[ilev][i][j];
      itwb=1;
    } else {
      zsnow_=HGT_arr3d[ilev0][i][j]+(T_arr3d[ilev0][i][j]-T_crit)/gam;
    }
  }
  if (ittt==1) {
    if (itwb==1) zsnow_arr2d[i][j]=(zsnowt+zsnowtwb)/2.;
    else zsnow_arr2d[i][j]=zsnowt;
  } else {
    if (itwb==1) zsnow_arr2d[i][j]=zsnowtwb;
    else zsnow_arr2d[i][j]=zsnow_;
  }
  if (zsnow_arr2d[i][j]<1.) zsnow_arr2d[i][j]=0.;
   }
  }

    /* This is the original smooth_snow subroutine:*/
    
    for (j=0; j<ny; j++) {
    j1=j-dj;
    if (j1<0) j1=0;
    j2=j+dj;
    if (j2>=ny) j2=ny-1;
    for (i=0; i<nx; i++) {
      i1=i-di;
      if (i1<0) i1=0;
      i2=i+di;
      if (i2>=nx) i2=nx-1;
      sum=0.;
      wsum=0.;
      for (ii=i1; ii<=i2; ii++) {
        for (jj=j1; jj<=j2; jj++) {
          wgt=1.;
          sum=sum+wgt*zsnow_arr2d[ii][jj];
          wsum=wsum+wgt;
        }
      }
      zsnowm[i][j]=sum/wsum;
    }
  }
  for (j=0; j<ny; j++) {
    for (i=0; i<nx; i++) {
      zsnow_arr2d[i][j]=zsnowm[i][j];
    }
  }

 /*********************************************/
  
 /* Write out the GRIB record for SNOWFALL LINE: */
 
 		array = (float *) malloc(nxny * sizeof(float));
		if (array == NULL) {
	         fprintf(stderr,"memory allocation failed\n");
		 exit(8);
		}

                i=0;
		for (b = 0; b < ny; b++) {
		 for (a = 0; a < nx; a++) {
		  array[i] = zsnow_arr2d[a][b] ;
		  i++;
		  }
		 }		 
		set_BDSMaxBits(16);
                set_BDSMinBits(12);
                bms = mk_BMS(snowpds, array, &nxny, UNDEFINED_LOW, UNDEFINED_HIGH);
	        bds = mk_BDS(snowpds, array, nxny);
                wrt_grib_msg(output, snowpds, snowgds, bms, bds);
	        free(bds);
	        if (bms) free(bms);
		free(array);
 
 /* deallocate all fields that are already unnecessary: */
		    for (ilev = 0; ilev < NLEV; ilev++) {
		      for (a = 0; a < nx; a++) {
		       free(T_arr3d[ilev][a]);
		       free(HGT_arr3d[ilev][a]);
		       free(RH_arr3d[ilev][a]);
		      }
		      free(T_arr3d[ilev]);
		      free(HGT_arr3d[ilev]);
		      free(RH_arr3d[ilev]);
		    }
		    free(T_arr3d);
 		    free(HGT_arr3d);
		    free(RH_arr3d);
		    for (a = 0; a < nx; a++) {
		     free(topo_arr2d[a]);
		     free(zsnow_arr2d[a]);
		     free(zsnowm[a]);
		    }
		    free(topo_arr2d);
		    free(zsnow_arr2d);
		    free(zsnowm);

/* Deallocation done */
 fclose(input);
 fclose(output);

    exit(0);
}




