#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stddef.h>
#include <math.h>
#include <float.h>


/*
 * This prog reads T, RH, PHI, topo from GRIB and creates a new GRIB record 
 * with Trigger-Temperature (Ausloesetemperatur)
 *
 * shamelessly stolen from Wesley Ebisuzaki
 * adapted by A.Kann for Ttrigger
 * adapted by F.Weidle to get rid of gribex
 */

#define cT 273.15

float L=2.5e6;
float cp=1005.;
float eps=0.622;
float aes=17.27;		
float bes=35.86;		
float e0=610.8; 
float R_=287.04;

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

float *trigger(float *HGT_arr3d, float *T_arr3d, float *RH_arr3d, float *psurf_arr2d, float *topo_arr2d, float *pniveau, int nx, int ny, int nlev, float *Tausl_arr2d) {

    float *TD_arr3d;
    int a, b, ilev;

/* These are definitions for convective temperature */
  float h1es,h2es,ps,tds,pws,pws2,qs,ttaus,ppaus,qstt,qstt2;
  int levstart;
/********************************************/

      
  TD_arr3d = (float *) malloc(nlev*nx*ny * sizeof(float*));

  for (ilev=0; ilev<nlev-1; ilev++) {
    for (b = 0; b < ny; b++) {
      for (a = 0; a < nx; a++) {
        if (RH_arr3d[ilev*nx*ny+b*nx+a] < 0.01) RH_arr3d[ilev*nx*ny+b*nx+a]=0.01;
          h1es=(T_arr3d[ilev*nx*ny+b*nx+a]-bes)*log(RH_arr3d[ilev*nx*ny+b*nx+a]);
          h2es=bes-T_arr3d[ilev*nx*ny+b*nx+a];
          TD_arr3d[ilev*nx*ny+b*nx+a]=(bes*h1es+aes*T_arr3d[ilev*nx*ny+b*nx+a]*h2es)/(h1es+aes*h2es);
        }
      }
    }
    for (b=0; b<ny; b++) {
      for (a=0; a<nx; a++) {
        tds=TD_arr3d[1*nx*ny+nx*b+a];
        ps=pniveau[1]*100.;
        levstart=1;
    
        for (ilev=0; ilev<nlev-1; ilev++) {
          if (topo_arr2d[b*nx+a] > HGT_arr3d[ilev*nx*ny+nx*b+a]) {
            tds=exp((log(TD_arr3d[ilev*nx*ny+nx*b+a])-log(TD_arr3d[(ilev+1)*nx*ny+nx*b+a]))/(HGT_arr3d[ilev*nx*ny+nx*b+a]-HGT_arr3d[(ilev+1)*nx*ny+nx*b+a])*(topo_arr2d[b*nx+a]-HGT_arr3d[(ilev+1)*nx*ny+nx*b+a]))*(TD_arr3d[(ilev+1)*nx*ny+nx*b+a]);
            ps=exp((log(pniveau[ilev]*100.)-log(pniveau[ilev+1]*100.))/(HGT_arr3d[ilev*nx*ny+nx*b+a]-HGT_arr3d[(ilev+1)*nx*ny+nx*b+a])*(topo_arr2d[b*nx+a]-HGT_arr3d[(ilev+1)*nx*ny+nx*b+a]))*(pniveau[ilev+1]*100);
            levstart=ilev;
          }
        }
    
        pws=es(tds);
        qs=eps*pws/(ps-pws);
        ttaus=TD_arr3d[levstart*nx*ny+nx*b+a];

        for (ilev=levstart; ilev<nlev-1; ilev++) {
          pws=es(T_arr3d[ilev*nx*ny+nx*b+a]);
          qstt=eps*pws/(pniveau[ilev]*100.-pws);
          pws2=es(T_arr3d[(ilev+1)*nx*ny+nx*b+a]);
          qstt2=eps*pws2/(pniveau[ilev+1]*100.-pws2);
     
	  if (qstt >= qs) {
            ttaus=exp((log(T_arr3d[ilev*nx*ny+nx*b+a])-log(T_arr3d[(ilev+1)*nx*ny+nx*b+a]))/(qstt-qstt2)*(qs-qstt2))*T_arr3d[(ilev+1)*nx*ny+nx*b+a];
            ppaus=exp((log(pniveau[ilev]*100)-log(pniveau[ilev+1]*100))/(qstt-qstt2)*(qs-qstt2))*pniveau[ilev+1]*100.;
          }
        } 
        Tausl_arr2d[nx*b+a]=ttaus*(pow((psurf_arr2d[nx*b+a]*100./ppaus),(R_/cp)));
      }
    }
  return Tausl_arr2d;
  exit(0);
}




