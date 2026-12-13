#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define NF 89
#define PAD 600
static int pa[PAD], pr[PAD];
static int C[N], a[N];
static long long E, delta[NF];
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec;}
static void rebuild(void){
  memset(pa,0,sizeof(pa)); memset(pr,0,sizeof(pr));
  for(int i=0;i<N;i++){ pa[N+i]=a[i]; pr[N+(N-1-i)]=a[i]; }
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static void set_bits(unsigned long long b1,unsigned long long b2){
  for(int i=0;i<NF;i++) a[i] = ((i<64? (b1>>i):(b2>>(i-64)))&1ULL)?1:-1;
  for(int i=0;i<NF;i++) a[176-i]=((i&1)?-a[i]:a[i]);
  a[177]=1;
  rebuild();
}
static inline void compute_deltas(void){
  for(int i=0;i<NF;i++){
    int p=i,q=176-i;
    int ap=pa[N+p], aq=(p==q)?0:pa[N+q];
    const int *pp=pa+N+p,*qq=pa+N+q,*rp=pr+355-p,*rq=pr+355-q;
    long long s2=0;
    for(int k=1;k<N;k++){ int s=rp[k]+pp[k], t=rq[k]+qq[k]; int nc=C[k]-2*ap*s-2*aq*t; s2+=(long long)nc*nc; }
    if(p!=q){ int dk=q-p; int s0=pa[N+p-dk]+pa[N+p+dk], t0=pa[N+q-dk]+pa[N+q+dk];
      int nc=C[dk]-2*ap*s0-2*aq*t0, nc2=nc+4*ap*aq; s2+=(long long)nc2*nc2-(long long)nc*nc; }
    delta[i]=s2-E;
  }
}
static inline void apply(int i){
  int p=i,q=176-i;
  int ap=pa[N+p], aq=(p==q)?0:pa[N+q];
  const int *pp=pa+N+p,*qq=pa+N+q,*rp=pr+355-p,*rq=pr+355-q;
  for(int k=1;k<N;k++){ int s=rp[k]+pp[k], t=rq[k]+qq[k]; C[k]=C[k]-2*ap*s-2*aq*t; }
  if(p!=q) C[q-p]+=4*ap*aq;
  E+=delta[i];
  a[p]=-a[p]; pa[N+p]=a[p]; pr[N+N-1-p]=a[p];
  if(p!=q){ a[q]=-a[q]; pa[N+q]=a[q]; pr[N+N-1-q]=a[q]; }
}
static long long bestE; static int besta[N];
static const char*bf="best.txt";
static void savebest(void){ FILE*f=fopen(bf,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static void note(void){ if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest(); } }
static int descend(int lim){
  int it=0;
  for(;;){
    compute_deltas();
    int bj=-1; long long bd=-1;
    for(int i=0;i<NF;i++) if(delta[i]<bd){bd=delta[i];bj=i;}
    if(bj<0||it>=lim) break;
    apply(bj); it++; note();
  }
  return it;
}
static int tabu[NF];
static long long tabu_refine(int iters){
  int tmp[N]; long long bE=E; memcpy(tmp,a,sizeof(tmp));
  for(int i=0;i<NF;i++) tabu[i]=0;
  for(int iter=0;iter<iters;iter++){
    compute_deltas();
    int bj=-1; long long bd=1LL<<62;
    for(int i=0;i<NF;i++){ long long d=delta[i];
      if(tabu[i]>iter && E+d>=bE) continue;
      if(d<bd){bd=d;bj=i;} }
    if(bj<0) for(int i=0;i<NF;i++) if(delta[i]<bd){bd=delta[i];bj=i;}
    apply(bj); tabu[bj]=iter+2+(int)(rnd()%6); note();
    if(E<bE){bE=E; memcpy(tmp,a,sizeof(tmp));}
  }
  if(bE<E){ memcpy(a,tmp,sizeof(a)); rebuild(); }
  return bE;
}
#define POP 8
static unsigned long long pop1[POP],pop2[POP]; static long long popE[POP];
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  int mode=atoi(argv[3]);
  int refine=atoi(argv[4]);
  for(int i=0;i<100;i++) rnd();
  bestE=1LL<<60;
  double t0=now(); long long off=0;
  if(mode==0){ /* plain descent restarts */
    while(now()-t0<tlim){ set_bits(((unsigned long long)rnd()<<32)|rnd(),((unsigned long long)rnd()<<32)|rnd()); descend(100000); }
  } else {
    for(int p=0;p<POP;p++){
      set_bits(((unsigned long long)rnd()<<32)|rnd(),((unsigned long long)rnd()<<32)|rnd());
      descend(100000);
      if(refine>0) tabu_refine(refine);
      pop1[p]=0;pop2[p]=0;
      for(int i=0;i<NF;i++){ if(a[i]>0){ if(i<64) pop1[p]|=1ULL<<i; else pop2[p]|=1ULL<<(i-64);} }
      popE[p]=E;
    }
    while(now()-t0<tlim){
      int p1=rnd()%POP,p2=rnd()%POP; if(popE[p2]<popE[p1]) p1=p2;
      int q1=rnd()%POP,q2=rnd()%POP; if(popE[q2]<popE[q1]) q1=q2;
      if(p1==q1) q1=rnd()%POP;
      unsigned long long c1=0,c2=0;
      for(int i=0;i<NF;i++){ unsigned long long src = ((i<64?(pop1[p1]>>i):(pop2[p1]>>(i-64)))&1ULL)? pop1[p1] : pop1[q1]; 
        int bit = (i<64? (pop1[ ( ( (i<64?(pop1[p1]>>i):(pop2[p1]>>(i-64)))&1ULL)? p1:q1 ) ]>>i)&1ULL : 0);
        (void)src;(void)bit; }
      /* simple uniform crossover on bits */
      for(int i=0;i<NF;i++){
        unsigned long long b1=(i<64)?((pop1[p1]>>i)&1ULL):((pop2[p1]>>(i-64))&1ULL);
        unsigned long long b2=(i<64)?((pop1[q1]>>i)&1ULL):((pop2[q1]>>(i-64))&1ULL);
        unsigned long long v=(rnd()&1)?b1:b2;
        if(v){ if(i<64) c1|=1ULL<<i; else c2|=1ULL<<(i-64); }
      }
      set_bits(c1,c2);
      descend(100000);
      if(refine>0) tabu_refine(refine);
      off++;
      int w=0; for(int p=1;p<POP;p++) if(popE[p]>popE[w]) w=p;
      if(E<popE[w]){
        int dup=0;
        for(int p=0;p<POP;p++) if(popE[p]==E && pop1[p]==c1 && pop2[p]==c2){dup=1;break;}
        if(!dup){ pop1[w]=c1;pop2[w]=c2;popE[w]=E; }
      }
    }
  }
  printf("mode=%d refine=%d BEST %lld off=%lld t=%.2f\n",mode,refine,bestE,off,now()-t0);
  return 0;
}
