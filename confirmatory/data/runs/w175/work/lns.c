#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include <string.h>

#define N 178
#define PAD 3*N
#define OFF N
#define W 13

static int a[N],Ap[PAD],C[N],d[N];
static int bestE=1<<30,bestA[N];
static double deadline;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(void){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static int curE(void){int e=0;for(int k=1;k<N;k++)e+=C[k]*C[k];return e;}
static void recompute(void){
  memset(Ap,0,sizeof(int)*PAD);
  for(int i=0;i<N;i++)Ap[OFF+i]=a[i];
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
}
static inline void flip(int j){
  int aj=Ap[OFF+j];const int*p=Ap+OFF+j;
  for(int k=1;k<N;k++){int dk=-2*aj*(p[-k]+p[k]);C[k]+=dk;}
  Ap[OFF+j]=-aj;
}
static void save(void){
  FILE*f=fopen("best_seq.txt","w");
  for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
  fprintf(stderr,"E=%d MF=%.5f score=%ld\n",bestE,(double)N*N/(2.0*bestE),(long)(15842000000LL/bestE));
}
/* exhaustive optimisation over window [p,p+w); returns new E */
static int window(int p,int w){
  int orig[W];
  for(int i=0;i<w;i++)orig[i]=a[p+i];
  int cur=curE(),be=cur;
  unsigned bestt=0;
  for(unsigned t=1;t<(1u<<w);t++){
    int idx=__builtin_ctz(t);
    flip(p+idx);
    int e=curE();
    if(e<be){be=e;bestt=t;}
  }
  unsigned g=bestt^(bestt>>1);
  for(int i=0;i<w;i++)a[p+i]=orig[i];
  for(int i=0;i<w;i++) if((g>>i)&1) a[p+i]=-a[p+i];
  recompute();
  return curE();
}
int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):20.0;
  int w=argc>2?atoi(argv[2]):W;
  const char*sf=argc>3?argv[3]:NULL;
  rs+= (uint64_t)(argc>4?atoll(argv[4]):1)*0x9E3779B97F4A7C15ULL;
  for(int i=0;i<20;i++)rnd();
  deadline=now()+secs;
  int i=0,c;
  if(sf){FILE*f=fopen(sf,"r");while((c=fgetc(f))!=EOF&&i<N){if(c=='+')a[i++]=1;else if(c=='-')a[i++]=-1;}fclose(f);}
  while(i<N){a[i++]=(rnd()&1)?1:-1;}
  a[0]=1;
  recompute();
  int E=curE();
  bestE=E;memcpy(bestA,a,sizeof a);save();
  long long passes=0;
  int order[N];
  for(int t=0;t<N;t++)order[t]=t;
  while(now()<deadline){
    for(int t=N-1;t>0;t--){int u=(int)(rnd()%(t+1));int tmp=order[t];order[t]=order[u];order[u]=tmp;}
    int improved=0;
    for(int t=0;t<N;t++){
      int p=order[t];
      if(p<1||p+w>N)continue;
      int before=E;
      E=window(p,w);
      if(E<before)improved=1;
      if(E<bestE){bestE=E;memcpy(bestA,a,sizeof a);save();}
      if(now()>=deadline)break;
    }
    passes++;
    if(!improved){
      memcpy(a,bestA,sizeof a);recompute();E=curE();
      int np=2+(int)(rnd()%14);
      for(int t=0;t<np;t++){int j=1+(int)(rnd()%(N-1));a[j]=-a[j];}
      recompute();E=curE();
    }
  }
  fprintf(stderr,"passes=%lld best=%d MF=%.4f\n",passes,bestE,(double)N*N/(2.0*bestE));
  return 0;
}
