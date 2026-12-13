#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int K[N*N],Kd[N];
static int x[N],g[N],dd[N];
static long long E;
static int bx[N]; static long long bE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static void recompute(){
  for(int j=0;j<N;j++){long long s=0; const int*r=K+j*N; for(int i=0;i<N;i++) s+=(long long)r[i]*x[i]; g[j]=(int)s;}
  E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*g[i];
  for(int i=0;i<N;i++) dd[i]=-4*x[i]*g[i]+4*Kd[i];
}
static inline void flip(int i){
  int xi=x[i]; E+=(long long)(-4*xi*g[i]+4*Kd[i]);
  for(int j=0;j<N;j++) g[j]-=2*xi*K[j*N+i];
  x[i]=-xi;
  for(int j=0;j<N;j++) dd[j]=-4*x[j]*g[j]+4*Kd[j];
}
static int argmin(){int bi=0; for(int j=1;j<N;j++) if(dd[j]<dd[bi]) bi=j; return bi;}
#define TOP 32
static void descend(int full){
  while(1){
    int i=argmin(); 
    while(dd[i]<0){ flip(i); i=argmin(); }
    // pair moves using TOP smallest d indices
    int idx[TOP]; static char used[N];
    memset(used,0,N);
    for(int t=0;t<TOP;t++){ int bj=-1; for(int j=0;j<N;j++) if(!used[j]&&(bj<0||dd[j]<dd[bj])) bj=j; used[bj]=1; idx[t]=bj; }
    long long bestv=0; int bi=-1,bj=-1;
    int lim = full?N:TOP;
    for(int t=0;t<(full?N:TOP);t++){ int a = full? t : idx[t];
      for(int j=0;j<N;j++){ if(j==a) continue;
        long long v=(long long)dd[a]+dd[j]+8LL*K[a*N+j]*x[a]*x[j];
        if(v<bestv){bestv=v;bi=a;bj=j;}
      }
    }
    if(bi>=0){ flip(bi); flip(bj); continue; }
    // 3-flip restricted
    long long b3=0; int a1=-1,a2=-1,a3=-1;
    int M = full?N:TOP;
    for(int p=0;p<M;p++){ int a = full? p : idx[p];
      for(int q=p+1;q<M;q++){ int b = full? q : idx[q];
        long long dab=(long long)dd[a]+dd[b]+8LL*K[a*N+b]*x[a]*x[b];
        for(int r=q+1;r<M;r++){ int c = full? r : idx[r];
          long long v=dab+dd[c]+8LL*(K[a*N+c]*x[a]*x[c]+K[b*N+c]*x[b]*x[c]);
          if(v<b3){b3=v;a1=a;a2=b;a3=c;}
        }
      }
    }
    if(a1<0) return;
    flip(a1); flip(a2); flip(a3);
  }
}
static void save(const char*fn){ FILE*f=fopen(fn,"wb"); for(int i=0;i<N;i++) fputc(x[i]==1?'+':'-',f); fputc('\n',f); fclose(f);}
static void loadx(const char*fn){ FILE*f=fopen(fn,"r"); if(!f){printf("nox\n");exit(1);} int c; for(int i=0;i<N;i++){do{c=fgetc(f);}while(c!='+'&&c!='-'); x[i]=(c=='+')?1:-1;} fclose(f);}
int main(int argc,char**argv){
  unsigned long long seed=atoll(argv[1]); double secs=atof(argv[2]); 
  int Kmax=atoi(argv[5]); int T=atoi(argv[6]);
  FILE*f=fopen("K.bin","rb"); if(fread(K,sizeof(int),N*N,f)!=N*N) return 1; fclose(f);
  f=fopen("Kd.bin","rb"); if(fread(Kd,sizeof(int),N,f)!=N) return 1; fclose(f);
  rs=seed*2654435761ULL+777; for(int i=0;i<20;i++) rnd();
  loadx(argv[3]); recompute();
  descend(0);
  memcpy(bx,x,sizeof(x)); bE=E; save(argv[4]);
  printf("start E=%lld\n",E); fflush(stdout);
  static int xs[N],gs[N]; long long Es;
  clock_t t0=clock(); long long it=0, imp=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    it++;
    memcpy(xs,x,sizeof(x)); memcpy(gs,g,sizeof(g)); Es=E;
    int k=1+(int)(rnd()%(unsigned)Kmax);
    if(rnd()%3==0){ for(int t=0;t<k;t++) flip((int)(rnd()%N)); }
    else { int a=(int)(rnd()%N), b=a+k; if(b>N)b=N; for(int t=a;t<b;t++) flip(t); }
    descend(0);
    if(E<bE){ bE=E; memcpy(bx,x,sizeof(x)); save(argv[4]); imp++; }
    else if(E>Es+T){ memcpy(x,xs,sizeof(x)); memcpy(g,gs,sizeof(g)); E=Es; for(int j=0;j<N;j++) dd[j]=-4*x[j]*g[j]+4*Kd[j]; }
  }
  memcpy(x,bx,sizeof(x)); recompute(); descend(1);
  if(E<bE){bE=E; memcpy(bx,x,sizeof(x));}
  save(argv[4]);
  printf("done iters=%lld improved=%lld best=%lld\n",it,imp,bE);
  return 0;
}
