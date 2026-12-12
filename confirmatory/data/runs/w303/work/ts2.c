#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int A[N][N];      /* column-major access: A[j][i] */
static int x[N];
static int gain[N];
static int tabu[N];
static int L[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndn(int n){return (int)(rnd()%(unsigned)n);}
static long long energy(){
  long long E=0;
  for(int d=1;d<=N;d++){long long t=0;for(int i=d-1;i<N;i+=d){t+=x[i];E+=t*t;}}
  return E;
}
static void build(){
  for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){
    int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int g=a;
    int s=0; int mx= i>j?i:j;
    for(int d=1;d<=g;d++) if(g%d==0) s+= L[d]-mx/d+1;
    A[j-1][i-1]=s;
  }
}
static void setx(){
  for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s+=A[j][i]*x[j];gain[i]=4*x[i]*s-4*A[i][i];}
  memset(tabu,0,sizeof(tabu));
}
static inline void flip(int i){
  int og=gain[i];
  x[i]=-x[i];
  int xi=x[i];
  for(int j=0;j<N;j++) if(j!=i) gain[j]+= 8*x[j]*xi*A[j][i];
  gain[i]=-og;
}
int main(int argc,char**argv){
  build();
  long long iters=atoll(argv[1]);
  unsigned long long seed=strtoull(argv[2],0,10);
  int tenure=atoi(argv[3]);
  rs^=seed*2654435761ULL+12345;
  static int bestx[N]; long long bestE;
  FILE*f0=fopen("cur.txt","r");
  int loaded=0;
  if(f0){char buf[4096]; if(fgets(buf,4096,f0)){int k=0;for(char*p=buf;*p;p++){if(*p=='+'||*p=='-'){x[k++]=(*p=='+')?1:-1; if(k==N)break;}} if(k==N)loaded=1;} fclose(f0);}
  if(!loaded) for(int i=0;i<N;i++)x[i]=(rnd()&1)?1:-1;
  setx();
  bestE=energy(); memcpy(bestx,x,sizeof(x));
  long long cur=bestE, lastImp=0;
  for(long long it=1;it<=iters;it++){
    int bi=-1; long long bg=-(1LL<<60);
    for(int i=0;i<N;i++){
      if(tabu[i]<=it){ if(gain[i]>bg){bg=gain[i];bi=i;} }
    }
    if(bi<0){bi=rndn(N);bg=gain[bi];}
    else if(cur-bg<bestE){ /* aspiration: improving best */
      for(int i=0;i<N;i++) if(gain[i]>bg){bg=gain[i];bi=i;}
    }
    cur-=bg;
    flip(bi);
    tabu[bi]=it+tenure+rndn(tenure+1);
    if(cur<bestE){bestE=cur;memcpy(bestx,x,sizeof(x));lastImp=it;}
    if(it-lastImp> 30000){
      memcpy(x,bestx,sizeof(x)); setx(); cur=bestE;
      int k=2+rndn(10);
      for(int t=0;t<k;t++){int i=rndn(N);cur-=gain[i];flip(i);}
      lastImp=it;
    }
  }
  memcpy(x,bestx,sizeof(x)); setx();
  long long E=energy();
  printf("%lld\n",E);
  FILE*f=fopen("best_ts.txt","a");
  for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  FILE*g=fopen("cur.txt","w");
  for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  return 0;
}
