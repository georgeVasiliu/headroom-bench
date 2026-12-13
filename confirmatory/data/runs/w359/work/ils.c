#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+2];
static int *off, *S, *ent, *estart, *elen;
static long long E;
static int tot;
static int bestx[N+2];
static long long bestE = (long long)1<<62;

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
  if(k!=total){ fprintf(stderr,"size mismatch %d %d\n",k,total); exit(1); }
  fprintf(stderr,"entries %d tot %d\n",total,tot);
}

static void recompute(void){
  for(int d=1;d<=N;d++){
    int t=0; int o=off[d];
    for(int m=1;m<=N/d;m++){ t+=x[m*d]; S[o+m-1]=t; }
  }
  E=0;
  for(int d=1;d<=N;d++){ int o=off[d]; for(int m=1;m<=N/d;m++){ E += (long long)S[o+m-1]*S[o+m-1]; } }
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

static int order[N+1];

static void descent(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++){ int j=rndi(N)+1; int t=order[i]; order[i]=order[j]; order[j]=t; }
    for(int q=1;q<=N;q++){
      int i=order[q];
      long long dE=delta_flip(i);
      if(dE<0){ do_flip(i,dE); improved=1; }
    }
  }
}

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static void setx(int mode){
  if(mode==0){ for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1; }
  else if(mode==1){ for(int i=1;i<=N;i++) x[i]=bestx[i]; }
  else if(mode==2){ for(int i=1;i<=N;i++){ int t=i, c=0; while(t){ c+=t&1; t>>=1;} x[i]= ((i/2+c)&1)?-1:1; } }
  else { for(int i=1;i<=N;i++) x[i]= (i&1)?1:-1; }
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 30.0;
  rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL;
  build();
  for(int i=1;i<=N;i++) order[i]=i;
  setx(2); recompute(); bestE=E; memcpy(bestx,x,sizeof(x)); save("/work/best.txt");
  fprintf(stderr,"start tm E=%lld score=%lld\n",E,(long long)(1000000000LL/E));
  int iter=0;
  double t0=now();
  while(now()-t0 < tl){
    int mode;
    double r=rndd();
    if(r<0.45) mode=1; else if(r<0.55) mode=0; else mode=1;
    setx(mode);
    int kp = 3 + rndi(20);
    if(mode==1 && rndd()<0.5) kp = 30 + rndi(200);
    for(int t=0;t<kp;t++){ int i=rndi(N)+1; do_flip(i, delta_flip(i)); }
    descent();
    iter++;
    if(E<bestE){
      bestE=E; memcpy(bestx,x,sizeof(x)); save("/work/best.txt");
      fprintf(stderr,"iter %d E=%lld score=%lld t=%.1f\n",iter,E,(long long)(1000000000LL/E),now()-t0);
    }
    // random restart from best sometimes
    if(rndd()<0.02){ setx(0); }
  }
  fprintf(stderr,"final bestE=%lld iters=%d\n",bestE,iter);
  memcpy(x,bestx,sizeof(x)); recompute();
  fprintf(stderr,"recheck E=%lld score=%lld\n",E,(long long)(1000000000LL/E));
  save("/work/best.txt");
  return 0;
}
