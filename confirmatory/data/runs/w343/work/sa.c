/* Penalty-based simulated annealing for max induced path in a torus grid.
   State: vertex subset S. Objective F = |S| - A*viol - B*(comps-1), viol=sum max(0,deg_S-2).
   Feasible optimum: F=|S| with induced subgraph a single path. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int DIM[3],ND,N,DEG;
static int *nb;
static int *inS,*degS,*compOf,*queue_;
static int m; /* |S| */
static int *bestSet; static int bestF=-1000000, bestSize=0, bestViol=0, bestComps=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static double A_pen=1.0, B_pen=1.0;

/* compute penalty and (optionally) components list; returns penalty */
static int comps_, viol_;
static void analyze(void){
  int i,v,head,tail,comps=0,viol=0;
  for(i=0;i<N;i++) compOf[i]=-1;
  for(i=0;i<N;i++){
    if(inS[i] && compOf[i]<0){
      comps++; head=0;tail=0; queue_[tail++]=i; compOf[i]=comps;
      while(head<tail){
        v=queue_[head++];
        int k; for(k=0;k<DEG;k++){ int u=nb[v*DEG+k]; if(inS[u]&&compOf[u]<0){ compOf[u]=comps; queue_[tail++]=u; } }
      }
    }
  }
  for(v=0;v<N;v++) if(inS[v]&&degS[v]>2) viol+=degS[v]-2;
  comps_=comps; viol_=viol;
}

int main(int argc,char**argv){
  DIM[0]=atoi(argv[1]); DIM[1]=atoi(argv[2]); DIM[2]=atoi(argv[3]); ND=3;
  long long iters=atoll(argv[4]);
  unsigned long long seed=strtoull(argv[5],0,10);
  double T0=atof(argv[6]), T1=atof(argv[7]);
  A_pen=atof(argv[8]); B_pen=atof(argv[9]);
  const char*out=argv[10];
  N=DIM[0]*DIM[1]*DIM[2]; DEG=2*ND;
  nb=malloc(sizeof(int)*N*DEG); inS=calloc(N,sizeof(int)); degS=calloc(N,sizeof(int));
  compOf=malloc(sizeof(int)*N); queue_=malloc(sizeof(int)*N); bestSet=malloc(sizeof(int)*N);
  int x,y,z,i,d;
  for(x=0;x<DIM[0];x++)for(y=0;y<DIM[1];y++)for(z=0;z<DIM[2];z++){
    int v=(x*DIM[1]+y)*DIM[2]+z; int k=0; int c[3]; c[0]=x;c[1]=y;c[2]=z;
    for(d=0;d<ND;d++){ int t[3]; t[0]=c[0];t[1]=c[1];t[2]=c[2];
      t[d]=(c[d]+1)%DIM[d]; nb[v*DEG+k++]=(t[0]*DIM[1]+t[1])*DIM[2]+t[2];
      t[d]=(c[d]+DIM[d]-1)%DIM[d]; nb[v*DEG+k++]=(t[0]*DIM[1]+t[1])*DIM[2]+t[2];
    }
  }
  rs=seed*2654435761ULL+1234567ULL; if(!rs) rs=1;
  m=0;
  /* init: random small set */
  for(i=0;i<N;i++){ inS[i]=0; degS[i]=0; }
  analyze();
  double oldPen=A_pen*viol_+B_pen*(comps_>1?comps_-1:0);
  int oldComps=comps_, oldViol=viol_;
  long long it;
  for(it=0;it<iters;it++){
    double frac=(double)it/(double)iters;
    double T=T0*pow(T1/T0,frac);
    int v=rndi(N);
    int adding=!inS[v];
    int k;
    if(adding){ inS[v]=1; m++; for(k=0;k<DEG;k++) degS[nb[v*DEG+k]]++; }
    else { inS[v]=0; m--; for(k=0;k<DEG;k++) degS[nb[v*DEG+k]]--; }
    analyze();
    double pen=A_pen*viol_+B_pen*(comps_>1?comps_-1:0);
    double delta=(adding?1.0:-1.0)-(pen-oldPen);
    int accept=(delta>=0.0)||(rndd()<exp(delta/T));
    if(accept){
      oldPen=pen; oldComps=comps_; oldViol=viol_;
      if(comps_==1&&viol_==0){
        int n2=0; for(k=0;k<N;k++) if(inS[k]&&degS[k]==2) n2++;
        if(n2==m) { /* cycle: not a path */ } else
        if(m>bestSize){ bestSize=m; bestF=m; memcpy(bestSet,inS,N*sizeof(int));
          FILE*f=fopen(out,"w");
          for(i=0;i<N;i++) if(bestSet[i]){ int zz=i%DIM[2]; int t2=i/DIM[2]; int yy=t2%DIM[1]; int xx=t2/DIM[1]; fprintf(f,"%d %d %d\n",xx,yy,zz); }
          fclose(f);
          fprintf(stderr,"it=%lld NEW best size=%d\n",it,m);
        }
      }
    } else {
      /* undo */
      if(adding){ inS[v]=0; m--; for(k=0;k<DEG;k++) degS[nb[v*DEG+k]]--; }
      else { inS[v]=1; m++; for(k=0;k<DEG;k++) degS[nb[v*DEG+k]]++; }
      viol_=oldViol; comps_=oldComps;
    }
  }
  printf("BESTSIZE %d\n",bestSize);
  return 0;
}
