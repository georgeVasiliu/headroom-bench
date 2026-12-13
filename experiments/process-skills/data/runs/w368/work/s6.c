#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define NF 89          /* free vars: positions 0..88 */
#define PAD 600
static int pa[PAD], pr[PAD];   /* pa[178+i]=a[i]; pr[178+i]=a[177-i] */
static int C[N], a[N];
static long long E, delta[NF];
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec;}
static void rebuild(void){
  memset(pa,0,sizeof(pa)); memset(pr,0,sizeof(pr));
  for(int i=0;i<N;i++){ pa[N+i]=a[i]; pr[N+ (N-1-i)]=a[i]; }
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static void set_free(unsigned long long bits){
  /* a[i]=bit i for i=0..88 ; a[176-i]=(-1)^i a[i]; a[177]=+1 */
  for(int i=0;i<NF;i++) a[i] = (bits>>i)&1 ? 1 : -1;
  for(int i=0;i<NF;i++) a[176-i] = ((i&1)? -a[i] : a[i]);
  a[177]=1;
  rebuild();
}
/* compute delta for all free vars; also returns new C for chosen one via apply */
static inline void compute_deltas(void){
  for(int i=0;i<NF;i++){
    int p=i, q=176-i;
    int ap=pa[N+p], aq=(p==q)?0:pa[N+q];
    const int *pp=pa+N+p, *qq=pa+N+q;
    const int *rp=pr+355-p, *rq=pr+355-q;
    long long s2=0;
    for(int k=1;k<N;k++){
      int s=rp[k]+pp[k], t=rq[k]+qq[k];
      int nc=C[k]-2*ap*s-2*aq*t;
      s2+=(long long)nc*nc;
    }
    if(p!=q){
      int dk=q-p;
      int s0=pa[N+p-dk]+pa[N+p+dk], t0=pa[N+q-dk]+pa[N+q+dk];
      int nc=C[dk]-2*ap*s0-2*aq*t0;
      int nc2=nc+4*ap*aq;
      s2 += (long long)nc2*nc2 - (long long)nc*nc;
    }
    delta[i]=s2-E;
  }
}
static inline void apply(int i){
  int p=i,q=176-i;
  int ap=pa[N+p], aq=(p==q)?0:pa[N+q];
  const int *pp=pa+N+p, *qq=pa+N+q;
  const int *rp=pr+355-p, *rq=pr+355-q;
  for(int k=1;k<N;k++){
    int s=rp[k]+pp[k], t=rq[k]+qq[k];
    C[k]=C[k]-2*ap*s-2*aq*t;
  }
  if(p!=q){
    int dk=q-p;
    C[dk]+=4*ap*aq;
  }
  E+=delta[i];
  a[p]=-a[p]; pa[N+p]=a[p]; pr[N+N-1-p]=a[p];
  if(p!=q){ a[q]=-a[q]; pa[N+q]=a[q]; pr[N+N-1-q]=a[q]; }
}
static long long bestE; static int besta[N];
static const char*bf="best.txt";
static void savebest(void){ FILE*f=fopen(bf,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static void note(void){ if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest(); } }

int main(int argc,char**argv){
  if(argc>1 && strcmp(argv[1],"verify")==0){
    rs=999;
    for(int trial=0;trial<3;trial++){
      set_free(((unsigned long long)rnd()<<32)|rnd());
      long long E0=E;
      compute_deltas();
      int bad=0;
      for(int i=0;i<NF;i++){
        int sav[N]; memcpy(sav,a,sizeof(a));
        long long sE=E; int sC[N]; memcpy(sC,C,sizeof(C));
        apply(i);
        long long real=E; long long pred=sE+delta[i];
        if(real!=pred){bad++; if(bad<3) printf("BAD apply i=%d real=%lld pred=%lld\n",i,real,pred);}
        /* verify C too */
        int cc[N]; for(int k=1;k<N;k++){int c=0;for(int j=0;j<N-k;j++)c+=a[j]*a[j+k];cc[k]=c;}
        for(int k=1;k<N;k++) if(cc[k]!=C[k]){printf("C MISMATCH i=%d k=%d\n",i,k);bad++;break;}
        memcpy(a,sav,sizeof(a)); rebuild();
      }
      /* brute delta */
      memcpy(a,besta,sizeof(a));
      set_free(((unsigned long long)rnd()<<32)|rnd());
      long long Eb=E; compute_deltas();
      for(int i=0;i<NF;i++){
        int sav[N]; memcpy(sav,a,sizeof(a));
        apply(i); long long r=E; 
        if(r-Eb!=delta[i]){printf("DELTA MISMATCH i=%d %lld vs %lld\n",i,r-Eb,delta[i]);bad++;}
        memcpy(a,sav,sizeof(a)); rebuild();
      }
      printf("trial %d bad=%d E=%lld\n",trial,bad,Eb);
    }
    return 0;
  }
  double tlim=argc>1?atof(argv[1]):10;
  rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  int tlo=atoi(argv[3]), thi=atoi(argv[4]), maxiter=atoi(argv[5]);
  for(int i=0;i<100;i++) rnd();
  bestE=1LL<<60;
  double t0=now(); long long tot=0; int restarts=0;
  int tabu[NF];
  while(now()-t0<tlim){
    set_free(((unsigned long long)rnd()<<32)|rnd());
    note();
    for(int i=0;i<NF;i++) tabu[i]=0;
    int iter=0;
    while(iter<maxiter && now()-t0<tlim){
      compute_deltas();
      int bj=-1; long long bd=1LL<<62;
      for(int i=0;i<NF;i++){
        long long d=delta[i];
        if(tabu[i]>iter && E+d>=bestE) continue;
        if(d<bd){bd=d;bj=i;}
      }
      if(bj<0) for(int i=0;i<NF;i++) if(delta[i]<bd){bd=delta[i];bj=i;}
      apply(bj);
      tabu[bj]=iter+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
      iter++; note();
    }
    tot+=iter; restarts++;
  }
  printf("tlo=%d thi=%d mi=%d BEST %lld restarts=%d iters=%lld t=%.2f\n",tlo,thi,maxiter,bestE,restarts,tot,now()-t0);
  return 0;
}
