#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static int inS[NV];
static int nS[NV];
static int viol;
static int sizeS;
static int E;          /* edges inside V\S */
static int bestS[NV]; static int bestSize=NV+1;
static double tlimit;
static double LAM=12.0, MU=3.0;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long rs=88172645463325252UL;
static inline unsigned long xrnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xrnd()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int n){ return (int)(xrnd()%(unsigned long)n); }

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
static void recompute(void){
  memset(nS,0,sizeof(nS)); sizeS=0; E=0;
  for(int v=0;v<NV;v++) if(inS[v]) sizeS++;
  for(int v=0;v<NV;v++) if(inS[v]) for(int i=0;i<6;i++) nS[nbr[v][i]]++;
  for(int v=0;v<NV;v++) if(!inS[v]) for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]&&w>v) E++;}
  viol=0;
  for(int v=0;v<NV;v++) if(!inS[v] && nS[v]<4) viol++;
}
static int mcount(void){ return NV-sizeS; }
static int pen(void){ int p=mcount()-E-1; return p>0?p:0; }
static int cost(void){ return sizeS + (int)(LAM*viol) + (int)(MU*pen()); }

static void toggle(int v){
  int d = inS[v]? -1 : 1;
  if(inS[v]){ if(nS[v]<4) viol++; }
  else { if(nS[v]<4) viol--; }
  /* update E: number of neighbors not in S */
  if(d==1){ /* v added to S: edges v-w with w not in S are removed */
    for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]) E--;}
  } else { /* v removed from S: edges v-w with w not in S are added */
    for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]) E++;}
  }
  inS[v]^=1; sizeS+=d;
  for(int i=0;i<6;i++){
    int u=nbr[v][i];
    int was=(nS[u]<4 && !inS[u]);
    nS[u]+=d;
    int now=(nS[u]<4 && !inS[u]);
    if(was!=now) viol += was? -1:1;
  }
}

static void save_best(void){
  FILE*f=fopen("/work/sbest.txt","w");
  for(int v=0;v<NV;v++) if(!bestS[v]) fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);
  fclose(f);
  f=fopen("/work/sbestlen.txt","w"); fprintf(f,"%d\n",NV-bestSize); fclose(f);
}

static int comps(int *ncomp,int *ncycle,int *maxdeg,int *nleaf){
  static int seen[NV]; memset(seen,0,sizeof(seen));
  int nc=0,ncy=0,md=0,nl=0; int stack[NV];
  for(int v=0;v<NV;v++) if(!inS[v]&&!seen[v]){
    nc++; int sp=0; stack[sp++]=v; seen[v]=1; int verts=0,degsum=0,leaves=0;
    while(sp){int u=stack[--sp]; verts++; int d=0;
      for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inS[w]){d++; if(!seen[w]){seen[w]=1;stack[sp++]=w;}}}
      degsum+=d; if(d==1)leaves++; if(d>md)md=d;
    }
    if(degsum/2==verts) ncy++;
    nl+=leaves;
  }
  *ncomp=nc;*ncycle=ncy;*maxdeg=md;*nleaf=nl; return nc;
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static int load_file(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int v=0;v<NV;v++) inS[v]=1;
  int a,b,c;
  while(fscanf(f,"%d %d %d",&a,&b,&c)==3){ inS[vid(a,b,c)]=0; }
  fclose(f); return 1;
}

int main(int argc,char**argv){
  build();
  tlimit=argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=strtoul(argv[2],0,10)*2654435761UL+12345;
  double t0=now();
  long iters=0;
  int seedfile = argc>3?1:0;
  while(now()-t0<tlimit){
    if(seedfile && load_file("/work/sbest.txt")) { seedfile=0; }
    else for(int v=0;v<NV;v++) inS[v]=(urand()<0.45);
    recompute();
    for(int pass=0;pass<3;pass++) for(int v=0;v<NV;v++) if(inS[v]){ toggle(v); if(viol>0||pen()>0) toggle(v); }
    if(viol==0&&pen()==0&&sizeS<bestSize){bestSize=sizeS;memcpy(bestS,inS,sizeof(inS));save_best();
      fprintf(stderr,"[%6.2f] m=%d viol=0 pen=0\n",now()-t0,NV-bestSize);}
    double T0=1.5,T1=0.03;
    long maxit=3000000;
    for(long it=0;it<maxit;it++){
      double T=T0*pow(T1/T0,(double)it/(double)maxit);
      int v;
      if(viol>0 && urand()<0.5){
        /* pick a violated vertex, toggle one of its non-S neighbors */
        int tries=0; v=rnd(NV);
        while(tries<200 && !(!inS[v]&&nS[v]<4)){ v=rnd(NV); tries++; }
        /* choose a non-S neighbor of v */
        int cand[6],n=0;
        for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]) cand[n++]=w;}
        if(n>0 && urand()<0.7) v=cand[rnd(n)];
      } else v=rnd(NV);
      int c0=cost(); toggle(v); int c1=cost();
      if(!(c1<=c0||urand()<exp(-(c1-c0)/T))) toggle(v);
      iters++;
      if(viol==0&&pen()==0&&sizeS<bestSize){bestSize=sizeS;memcpy(bestS,inS,sizeof(inS));save_best();
        fprintf(stderr,"[%6.2f] m=%d (size %d) E=%d\n",now()-t0,NV-bestSize,sizeS,E);}
      if((it&65535)==0 && now()-t0>tlimit) break;
    }
  }
  memcpy(inS,bestS,sizeof(inS)); recompute();
  int nc,ncy,md,nl; comps(&nc,&ncy,&md,&nl);
  fprintf(stderr,"done m=%d size=%d comps=%d cycles=%d maxdeg=%d leaves=%d viol=%d pen=%d iters=%ld\n",
     NV-bestSize,bestSize,nc,ncy,md,nl,viol,pen(),iters);
  save_best();
  return 0;
}
