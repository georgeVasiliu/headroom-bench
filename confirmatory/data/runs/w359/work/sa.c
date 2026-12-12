#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+2], bestx[N+2];
static int *off, *S, *ent, *estart, *elen;
static long long E, bestE;
static int tot;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void build(void){
  off = malloc((N+2)*sizeof(int));
  int p=0;
  for(int d=1; d<=N; d++){ off[d]=p; p += N/d; }
  tot=p; S=malloc(tot*sizeof(int));
  estart=malloc((N+1)*sizeof(int)); elen=malloc((N+1)*sizeof(int));
  int total=0;
  for(int i=1;i<=N;i++){
    int c=0;
    for(int d=1;d*d<=i;d++) if(i%d==0){
      c += (N/d - i/d + 1);
      if(d!=i/d){ int d2=i/d; c += (N/d2 - i/d2 + 1); }
    }
    estart[i]=total; elen[i]=c; total+=c;
  }
  ent=malloc(total*sizeof(int));
  int k=0;
  for(int i=1;i<=N;i++){
    for(int d=1; d<=i; d++) if(i%d==0){
      int m0=i/d;
      for(int m=m0; m<=N/d; m++) ent[k++]=off[d]+m-1;
    }
  }
  if(k!=total){ fprintf(stderr,"size mismatch\n"); exit(1); }
}

static void recompute(void){
  for(int d=1;d<=N;d++){
    int t=0; int o=off[d];
    for(int m=1;m<=N/d;m++){ t+=x[m*d]; S[o+m-1]=t; }
  }
  E=0;
  for(int d=1;d<=N;d++){ int o=off[d]; for(int m=1;m<=N/d;m++) E += (long long)S[o+m-1]*S[o+m-1]; }
}

static inline long long delta_flip(int i){
  int delta = -2*x[i];
  int s=estart[i], e=s+elen[i];
  long long T=0;
  for(int k=s;k<e;k++) T += S[ent[k]];
  return 2LL*delta*T + 4LL*(e-s);
}
static inline void do_flip(int i, long long dE){
  int delta=-2*x[i];
  int s=estart[i], e=s+elen[i];
  for(int k=s;k<e;k++) S[ent[k]] += delta;
  x[i] = -x[i];
  E += dE;
}

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int order[N+1];
static void descent(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=N;i>1;i--){ int j=rndi(i)+1; int t=order[i]; order[i]=order[j]; order[j]=t; }
    for(int q=1;q<=N;q++){
      int i=order[q];
      long long dE=delta_flip(i);
      if(dE<0){ do_flip(i,dE); improved=1; }
    }
  }
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 20.0;
  rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 1)*0x9E3779B97F4A7C15ULL;
  build();
  for(int i=1;i<=N;i++) order[i]=i;
  // start from thue-morse-ish
  for(int i=1;i<=N;i++){ int t=i,c=0; while(t){c+=t&1;t>>=1;} x[i]= ((i/2+c)&1)?-1:1; }
  recompute(); bestE=E; memcpy(bestx,x,sizeof(x)); savebest("/work/best.txt");
  fprintf(stderr,"start E=%lld\n",E);
  double t0=now();
  long long steps=0;
  int round=0;
  while(now()-t0<tl){
    round++;
    // SA from best (or random for diversity)
    memcpy(x,bestx,sizeof(x)); recompute();
    if(round%5==0){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; recompute(); }
    double T0 = (round%5==0)? 30.0 : 6.0;
    long long nsteps = 3000000;
    double Tend=0.35;
    for(long long st=0; st<nsteps; st++){
      double T = T0*pow(Tend/T0, (double)st/nsteps);
      int i=rndi(N)+1;
      long long dE=delta_flip(i);
      if(dE<=0 || rndd() < exp(-(double)dE/T)) do_flip(i,dE);
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest("/work/best.txt");
        fprintf(stderr,"round %d step %lld E=%lld score=%lld t=%.1f\n",round,st,E,1000000000LL/E,now()-t0); }
    }
    steps+=nsteps;
    memcpy(x,bestx,sizeof(x)); recompute(); descent();
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest("/work/best.txt");
      fprintf(stderr,"after descent round %d E=%lld score=%lld\n",round,E,1000000000LL/E); }
  }
  memcpy(x,bestx,sizeof(x)); recompute();
  fprintf(stderr,"FINAL E=%lld score=%lld steps=%lld\n",E,1000000000LL/E,steps);
  savebest("/work/best.txt");
  return 0;
}
