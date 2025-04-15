#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>

/*
 * This prog reads T, RH, PHI, topo from GRIB and creates a new GRIB record 
 * with snowline
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for snowline calculation
 * adapted by F.Weidle to get rid of gribex
 */

#define cT 273.15

float L=2.5e6;
float cp=1005.;
float eps=0.622;
float a=17.27;		
float b=35.86;		
float e0=610.8; 
float Twb_crit=1.5+cT; /* Kelvin */
float T_crit=3.+cT;   /* Kelvin */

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

float *snowline(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *topo_arr2d, int64_t *pniveau, int nx, int ny, int nlev, float *zsnow_arr2d) {

   int i, j, ilev;

/* These are definitions for find_snow */
   int ittt,itwb,ilev0;
   float t1,t2,twb1,twb2,t_test,twb_test,zsnowt,zsnowtwb,zsnow_;
   float gam=0.006; 
  
/* These are definitions for smooth_snow */
   int i1,i2,j1,j2,ii,jj,di=2,dj=2;
   float sum,wsum,wgt,*zsnowm;
/********************************************/
      
 /* Now start the calculation of snowline according to Steinacker (Tw=1C, T=3C) */
   zsnowm = (float *) malloc(nx*ny * sizeof(float));

   /* This is the original find_snow subroutine:*/
   for (i=0; i<nx; i++) {
     for (j=0; j<ny; j++) {
       ittt=0;
       itwb=0;
       ilev=nlev-1;

       while (T_arr3d[ilev*nx*ny+i*ny+j]<Twb_crit&&ilev>0&&HGT_arr3d[ilev*nx*ny+i*ny+j]>topo_arr2d[i*ny+j]) 
         {ilev--;

         }  
         ilev++;
       do {
         ilev--;
         t_test=T_arr3d[ilev*nx*ny+i*ny+j];
         twb_test=Tw(1e2*pniveau[ilev],T_arr3d[ilev*nx*ny+i*ny+j],0.01*RH_arr3d[ilev*nx*ny+i*ny+j]);
       } while (t_test<T_crit&&twb_test<Twb_crit&&ilev>0&&HGT_arr3d[ilev*nx*ny+i*ny+j]>topo_arr2d[i*ny+j]);  
       ilev0=ilev;
       if (t_test>=T_crit) {
         t1=T_arr3d[ilev*nx*ny+i*ny+j];
         t2=T_arr3d[(ilev+1)*nx*ny+i*ny+j];
         if (t1!=t2) zsnowt=HGT_arr3d[ilev*nx*ny+i*ny+j]+(HGT_arr3d[(ilev+1)*nx*ny+i*ny+j]-HGT_arr3d[ilev*nx*ny+i*ny+j])*(T_crit-t1)/(t2-t1);
         else zsnowt=HGT_arr3d[ilev*nx*ny+i*ny+j];
         ittt=1;
       } else {
         if (twb_test>=Twb_crit) {
           twb1=Tw(1e2*pniveau[ilev],T_arr3d[ilev*nx*ny+i*ny+j],0.01*RH_arr3d[ilev*nx*ny+i*ny+j]);
           twb2=Tw(1e2*pniveau[ilev+1],T_arr3d[(ilev+1)*nx*ny+i*ny+j],0.01*RH_arr3d[(ilev+1)*nx*ny+i*ny+j]);
           if (twb1!=twb2) zsnowtwb=HGT_arr3d[ilev*nx*ny+i*ny+j]+(HGT_arr3d[(ilev+1)*nx*ny+i*ny+j]-HGT_arr3d[ilev*nx*ny+i*ny+j])*(Twb_crit-twb1)/(twb2-twb1);
           else zsnowtwb=HGT_arr3d[ilev*nx*ny+i*ny+j];
           itwb=1;
         } else {
           zsnow_=HGT_arr3d[ilev0*nx*ny+i*ny+j]+(T_arr3d[ilev0*nx*ny+i*ny+j]-T_crit)/gam;
         }
       }
       if (ittt==1) {
         if (itwb==1) zsnow_arr2d[i*ny+j]=(zsnowt+zsnowtwb)/2.;
         else zsnow_arr2d[i*ny+j]=zsnowt;
       } else {
         if (itwb==1) zsnow_arr2d[i*ny+j]=zsnowtwb;
         else zsnow_arr2d[i*ny+j]=zsnow_;
       }
       if (zsnow_arr2d[i*ny+j]<1.) zsnow_arr2d[i*ny+j]=0.;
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
            sum=sum+wgt*zsnow_arr2d[ii*ny+jj];
            wsum=wsum+wgt;
          }
        }
        zsnowm[i*ny+j]=sum/wsum;
      }
    }

    for (j=0; j<ny; j++) {
      for (i=0; i<nx; i++) {
        zsnow_arr2d[i*ny+j]=zsnowm[i*ny+j];
      }
    }
  return zsnow_arr2d;
}

