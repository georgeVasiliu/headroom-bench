#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define CX 7
#define CY 8
#define CZ 9
#define NC (CX*CY)
static int X=7,Y=8,Z=9;
static int nbcol[NC][4];
static unsigned short F[NC];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int colid(int x,int y){return x*CY+y;}
static int nv[NC][CZ]; /* deg */
static int comp[NC][CZ]; /* component id or -1 */
static int compsize[NC*CZ+2]; static int compispath[NC*CZ+2];
static int bestsize=0; static int bestF[NC];
static int VX[NC*CZ],VY[NC*CZ],VZ[NC*CZ];
static int order[NC*CZ];

static int eval(int *outSize){
  int n=0;
  for(int c=0;c<NC;c++){
    unsigned m=F[c];
    for(int z=0;z<CZ;z++) if(m>>z&1){
      int d=0;
      if(m>>((z+1)%CZ)&1) d++;
      if(m>>((z+CZ-1)%CZ)&1) d++;
      for(int k=0;k<4;k++){ int c2=nbcol[c][k]; if(F[c2]>>z&1) d++; }
      nv[c][z]=d;
    }
  }
  /* components among valid (d<=2) vertices */
  for(int c=0;c<NC;c++)for(int z=0;z<CZ;z++) comp[c][z]=-1;
  int ncomp=0;
  int totvalid=0;
  static int stk[NC*CZ];
  for(int c0=0;c0<NC;c0++)for(int z0=0;z0<CZ;z0++){
    if(!(F[c0]>>z0&1)) continue;
    if(nv[c0][z0]>2) continue;
    if(comp[c0][z0]!=-1) continue;
    int sp=0; stk[sp++]=c0*CZ+z0; comp[c0][z0]=ncomp; int cnt=0; int hasend=0;
    while(sp){
      int cur=stk[--sp]; int c=cur/CZ, z=cur%CZ; cnt++;
      int deg=0;
      int zz=(z+1)%CZ; if((F[c]>>zz&1)&&nv[c][zz]<=2){deg++; if(comp[c][zz]==-1){comp[c][zz]=ncomp;stk[sp++]=c*CZ+zz;}}
      zz=(z+CZ-1)%CZ; if((F[c]>>zz&1)&&nv[c][zz]<=2){deg++; if(comp[c][zz]==-1){comp[c][zz]=ncomp;stk[sp++]=c*CZ+zz;}}
      for(int k=0;k<4;k++){ int c2=nbcol[c][k]; if((F[c2]>>z&1)&&nv[c2][z]<=2){deg++; if(comp[c2][z]==-1){comp[c2][z]=ncomp;stk[sp++]=c2*CZ+z;}} }
      if(deg<2) hasend=1;
    }
    compsize[ncomp]=cnt; compispath[ncomp]=hasend; ncomp++; totvalid+=cnt;
  }
  int bs=0;
  for(int i=0;i<ncomp;i++) if(compispath[i]&&compsize[i]>bs) bs=compsize[i];
  *outSize=bs;
  return bs;
}
static int obj(int *sz){
  int s=eval(sz);
  /* tie-break */
  return s;
}
int main(int argc,char**argv){
  rngstate=argc>1?strtoull(argv[1],0,10):12345;
  double tlimit=argc>2?atof(argv[2]):20.0;
  double T0=argc>3?atof(argv[3]):1.0;
  double alpha=argc>4?atof(argv[4]):0.999;
  if(!rngstate) rngstate=88172645463325252ULL;
  for(int x=0;x<CX;x++)for(int y=0;y<CY;y++){
    int c=colid(x,y);
    nbcol[c][0]=colid((x+1)%CX,y); nbcol[c][1]=colid((x+CX-1)%CX,y);
    nbcol[c][2]=colid(x,(y+1)%CY); nbcol[c][3]=colid(x,(y+CY-1)%CY);
  }
  /* init: random 5-subsets */
  for(int c=0;c<NC;c++){
    unsigned m=0; int k=5;
    while(k){int z=rndint(CZ); if(!(m>>z&1)){m|=1u<<z;k--;}}
    F[c]=m;
  }
  clock_t t0=clock();
  int sz; int cur=obj(&sz);
  bestsize=cur; memcpy(bestF,F,sizeof F);
  double T=T0; long it=0;
  while(1){
    it++;
    if((it&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlimit) break;
      T=T0*pow(alpha,it/1000.0);
      if(T<0.05) T=0.05;
    }
    int c=rndint(NC);
    unsigned old=F[c];
    unsigned nm=old;
    int r=rndint(3);
    if(r==0){ int z=rndint(CZ); nm^=1u<<z; }
    else if(r==1){ /* shift all bits by 1 */
      nm=((old<<1)|(old>>(CZ-1)))&((1u<<CZ)-1);
    } else { int z=rndint(CZ); nm^=1u<<z; int z2=rndint(CZ); nm^=1u<<z2; }
    if(nm==old) continue;
    if(__builtin_popcount(nm)>6) continue;
    F[c]=nm;
    int s2; int v=obj(&s2);
    if(v>=cur || rndd()<exp((v-cur)/T)){ cur=v; if(v>bestsize||(v==bestsize&&0)){ if(v>bestsize){bestsize=v; memcpy(bestF,F,sizeof F);
        printf("t=%.2f best=%d it=%ld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestsize,it); fflush(stdout);} } }
    else F[c]=old;
  }
  printf("FINAL best=%d it=%ld\n",bestsize,it);
  /* extract path from bestF */
  memcpy(F,bestF,sizeof F);
  int s; eval(&s);
  /* find largest path comp */
  int bc=-1,bs=0;
  for(int i=0;i<NC*CZ;i++){ if(i<NC*CZ&&compsize[i]>bs&&compispath[i]&&i<1000){bc=i;bs=compsize[i];} }
  /* walk it */
  int startc=-1,startz=-1;
  for(int c=0;c<NC;c++)for(int z=0;z<CZ;z++) if(comp[c][z]==bc){ /* find an end: deg<2 */ 
    int d=0; unsigned m=F[c];
    if(m>>((z+1)%CZ)&1) d++; if(m>>((z+CZ-1)%CZ)&1) d++;
    for(int k=0;k<4;k++){int c2=nbcol[c][k]; if(F[c2]>>z&1) d++;}
    if(d<2){startc=c;startz=z;goto found;}
  }
  found:;
  FILE*f=fopen(argv[5]?argv[5]:"/work/sa.txt","w");
  if(startc<0){fprintf(stderr,"no start\n");return 1;}
  int c=startc,z=startz,prevz=-1,prevc=-1;
  int count=0;
  while(1){
    fprintf(f,"%d %d %d\n",c/CY,c%CY,z);
    count++;
    int nz=-1,nc2=-1;
    int cand[6][2]; int ncand=0;
    int zz=(z+1)%CZ; if((F[c]>>zz&1)&&!(c==prevc&&zz==prevz)){cand[ncand][0]=c;cand[ncand][1]=zz;ncand++;}
    zz=(z+CZ-1)%CZ; if((F[c]>>zz&1)&&!(c==prevc&&zz==prevz)){cand[ncand][0]=c;cand[ncand][1]=zz;ncand++;}
    for(int k=0;k<4;k++){int c2=nbcol[c][k]; if((F[c2]>>z&1)&&!(c2==prevc&&z==prevz)){cand[ncand][0]=c2;cand[ncand][1]=z;ncand++;}}
    if(ncand==0) break;
    /* avoid revisiting: simple: choose candidate not equal to prev; if only prev, stop */
    prevc=c; prevz=z;
    c=cand[0][0]; z=cand[0][1];
    if(count>1000) break;
  }
  fclose(f);
  printf("wrote %d\n",count);
  return 0;
}
