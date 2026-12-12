#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define NF 89
#define PAD 600
static int pa[PAD],pr[PAD],C[N],a[N];
static long long E,delta[NF];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void rebuild(void){
  memset(pa,0,sizeof(pa));memset(pr,0,sizeof(pr));
  for(int i=0;i<N;i++){pa[N+i]=a[i];pr[N+(N-1-i)]=a[i];}
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
static inline void compute_deltas(void){
  for(int i=0;i<NF;i++){
    int p=i,q=176-i,ap=pa[N+p],aq=(p==q)?0:pa[N+q];
    const int*pp=pa+N+p,*qq=pa+N+q,*rp=pr+355-p,*rq=pr+355-q;
    long long s2=0;
    for(int k=1;k<N;k++){int s=rp[k]+pp[k],t=rq[k]+qq[k];int nc=C[k]-2*ap*s-2*aq*t;s2+=(long long)nc*nc;}
    if(p!=q){int dk=q-p;int s0=pa[N+p-dk]+pa[N+p+dk],t0=pa[N+q-dk]+pa[N+q+dk];
      int nc=C[dk]-2*ap*s0-2*aq*t0,nc2=nc+4*ap*aq;s2+=(long long)nc2*nc2-(long long)nc*nc;}
    delta[i]=s2-E;
  }
}
static inline void apply(int i){
  int p=i,q=176-i,ap=pa[N+p],aq=(p==q)?0:pa[N+q];
  const int*pp=pa+N+p,*qq=pa+N+q,*rp=pr+355-p,*rq=pr+355-q;
  for(int k=1;k<N;k++){int s=rp[k]+pp[k],t=rq[k]+qq[k];C[k]=C[k]-2*ap*s-2*aq*t;}
  if(p!=q)C[q-p]+=4*ap*aq;
  E+=delta[i];
  a[p]=-a[p];pa[N+p]=a[p];pr[N+N-1-p]=a[p];
  if(p!=q){a[q]=-a[q];pa[N+q]=a[q];pr[N+N-1-q]=a[q];}
}
static long long bestE; static int besta[N]; static const char*out="f4.txt";
static void savebest(void){FILE*f=fopen(out,"w");for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  double tlim=atof(argv[1]);
  FILE*f=fopen(argv[2],"r"); char buf[1024]; 
  int n=0; while(fgets(buf,sizeof(buf),f)){ for(char*c=buf;*c;c++){ if(*c=='+'||*c=='-'){ if(n<N) a[n++]= (*c=='+')?1:-1; } } } fclose(f);
  if(argc>3) out=argv[3];
  rebuild(); bestE=E; memcpy(besta,a,sizeof(a)); savebest();
  double t0=now(); int tabu[NF];
  int tmp[N]; long long bE;
  while(now()-t0<tlim){
    memcpy(a,besta,sizeof(a)); rebuild(); bE=E; memcpy(tmp,a,sizeof(tmp));
    for(int i=0;i<NF;i++) tabu[i]=0;
    for(int iter=0;;iter++){
      if((iter&255)==0 && now()-t0>tlim) break;
      compute_deltas();
      int bj=-1; long long bd=1LL<<62;
      for(int i=0;i<NF;i++){long long d=delta[i]; if(tabu[i]>iter && E+d>=bE) continue; if(d<bd){bd=d;bj=i;}}
      if(bj<0) for(int i=0;i<NF;i++) if(delta[i]<bd){bd=delta[i];bj=i;}
      apply(bj); tabu[bj]=iter+3+(int)(rnd()%9);
      if(E<bE){bE=E;memcpy(tmp,a,sizeof(tmp)); if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();}}
    }
  }
  printf("BEST %lld t=%.2f\n",bestE,now()-t0);
  return 0;
}
