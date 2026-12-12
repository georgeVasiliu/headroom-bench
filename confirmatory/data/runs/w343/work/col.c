/* Column-arc construction search.
   Path = for columns (in a serpentine order over the (ua,va) plane), take a cyclic
   interval (arc) of the fiber axis, chained end-to-start with the next column.
   Constraints: arcs of columns adjacent in the plane but not consecutive in the order
   must be disjoint.  Maximize sum of arc lengths. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int D[3];
static int fib,ua,va;           /* fiber axis, row axis, col axis */
static int NA,NB;               /* dims of ua, va */
static int NC;                  /* number of columns */
static int ci[600],cj[600];     /* column coords by order index */
static int posc[64][64];
static int conf[600][8], nconf[600];
static int ell[600], arcS[600];
static int LF;                  /* fiber length */

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int base=0;

static void computeS(void){
  int i; arcS[0]=base;
  for(i=1;i<NC;i++) arcS[i]=(arcS[i-1]+ell[i-1]-1)%LF;
}
/* overlap count of arcs i,j */
static int overlap(int i,int j){
  int a[16],b[16],k,cnt=0;
  memset(a,0,sizeof(a)); memset(b,0,sizeof(b));
  for(k=0;k<ell[i];k++) a[(arcS[i]+k)%LF]=1;
  for(k=0;k<ell[j];k++) b[(arcS[j]+k)%LF]=1;
  for(k=0;k<LF;k++) if(a[k]&&b[k]) cnt++;
  return cnt;
}
static int violations(void){
  int i,j,v=0;
  computeS();
  for(i=0;i<NC;i++) for(j=0;j<nconf[i];j++){ int k=conf[i][j]; if(k>i) v+=overlap(i,k); }
  return v;
}
static int total(void){ int i,s=0; for(i=0;i<NC;i++) s+=ell[i]; return s; }

static int bestLen=0, bestEll[600], bestBase=0;

int main(int argc,char**argv){
  D[0]=atoi(argv[1]); D[1]=atoi(argv[2]); D[2]=atoi(argv[3]);
  fib=atoi(argv[4]);
  long long iters=atoll(argv[5]);
  rs=strtoull(argv[6],0,10)*2654435761ULL+1234567ULL; if(!rs)rs=1;
  const char*out=argv[7];
  ua=(fib+1)%3; va=(fib+2)%3;
  NA=D[ua]; NB=D[va]; LF=D[fib]; NC=NA*NB;
  int i,j,k,idx=0;
  for(i=0;i<NA;i++){
    if(i%2==0){ for(j=0;j<NB;j++){ ci[idx]=i; cj[idx]=j; posc[i][j]=idx; idx++; } }
    else { for(j=NB-1;j>=0;j--){ ci[idx]=i; cj[idx]=j; posc[i][j]=idx; idx++; } }
  }
  /* conflict pairs */
  for(i=0;i<NC;i++) nconf[i]=0;
  for(i=0;i<NC;i++){
    int a=ci[i],b=cj[i];
    int nb2[4][2]; int m2=0;
    nb2[m2][0]=(a+1)%NA; nb2[m2][1]=b; m2++;
    nb2[m2][0]=(a+NA-1)%NA; nb2[m2][1]=b; m2++;
    nb2[m2][0]=a; nb2[m2][1]=(b+1)%NB; m2++;
    nb2[m2][0]=a; nb2[m2][1]=(b+NB-1)%NB; m2++;
    for(k=0;k<m2;k++){
      int p=posc[nb2[k][0]][nb2[k][1]];
      if(abs(p-i)!=1){ conf[i][nconf[i]++]=p; }
    }
  }
  /* init */
  for(i=0;i<NC;i++) ell[i]=LF/2;
  base=0;
  int curTot=total(), curV=violations();
  double T=1.2;
  long long it;
  for(it=0;it<iters;it++){
    T=1.5*pow(0.02/1.5,(double)it/(double)iters)+0.05;
    int mv=rndi(NC);
    int old=ell[mv];
    int delta;
    if(rnd()&1) delta=1; else delta=-1;
    int nv=old+delta;
    if(nv<1||nv>LF-1) continue;
    ell[mv]=nv;
    int nt=total(), nvv=violations();
    double d=(nt-curTot) - 3.0*(nvv-curV);
    if(d>=0 || rndd()<exp(d/T)){
      curTot=nt; curV=nvv;
      if(curV==0 && curTot>bestLen){ bestLen=curTot; bestBase=base; memcpy(bestEll,ell,NC*sizeof(int));
        fprintf(stderr,"it=%lld len=%d viol=%d\n",it,curTot,curV); }
    } else ell[mv]=old;
    if((it%5000000)==4999999){ fprintf(stderr,"... it=%lld curTot=%d curV=%d best=%d\n",it,curTot,curV,bestLen); }
  }
  printf("BEST %d\n",bestLen);
  /* output path */
  FILE*f=fopen(out,"w");
  int b[600]; memcpy(b,bestEll,NC*sizeof(int)); int sv[600]; memcpy(sv,ell,NC*sizeof(int)); memcpy(ell,b,NC*sizeof(int)); base=bestBase; computeS();
  for(i=0;i<NC;i++){
    int a=ci[i],bb=cj[i];
    for(k=0;k<ell[i];k++){
      int c[3]; c[ua]=a; c[va]=bb; c[fib]=(arcS[i]+k)%LF;
      fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);
    }
  }
  fclose(f);
  return 0;
}
