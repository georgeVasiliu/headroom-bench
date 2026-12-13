#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int A[N][N];
static int x[N];
static int gain[N];
static int tabu[N];
static int L[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndn(int n){return (int)(rnd()%(unsigned)n);}
static long long energy_x(int*v){
  long long E=0;
  for(int d=1;d<=N;d++){long long t=0;for(int i=d-1;i<N;i+=d){t+=v[i];E+=t*t;}}
  return E;
}
static long long energy(){return energy_x(x);}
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
static long long descend2(int do3){
  int imp=1;
  while(imp){
    imp=0;
    for(int i=0;i<N;i++) if(gain[i]>0){flip(i);imp=1;}
    if(imp) continue;
    long long bestd=0; int bi=-1,bj=-1;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
      long long d=-(long long)gain[i]-gain[j]+8LL*A[j][i]*x[i]*x[j];
      if(d<bestd){bestd=d;bi=i;bj=j;}
    }
    if(bi>=0){flip(bi);flip(bj);imp=1;continue;}
    if(do3){
      /* best 3-flip */
      for(int i=0;i<N && bi<0;i++)for(int j=i+1;j<N && bi<0;j++){
        long long g2=gain[i]+gain[j]-8LL*A[j][i]*x[i]*x[j]; /* cost of flipping i,j */
        if(g2<=0) continue;
        for(int k=j+1;k<N;k++){
          long long d=g2+gain[k]-8LL*A[k][i]*x[i]*x[k]-8LL*A[k][j]*x[j]*x[k];
          if(d>0){bi=i;bj=j;break;}
        }
      }
      if(bi>=0){flip(bi);flip(bj);flip(2*bi+3);/*placeholder*/}
    }
  }
  return energy();
}
static int readseq(const char*fn,int*v){
  FILE*f=fopen(fn,"r"); if(!f)return 0; char buf[8192]; int ok=0;
  while(fgets(buf,8192,f)){int k=0;for(char*p=buf;p&&*p;p++){if(*p=='+'||*p=='-'){v[k++]=(*p=='+')?1:-1; if(k==N)break;}} if(k==N){ok=1;break;}}
  fclose(f); return ok;
}
static void writeseq(const char*fn,int*v){
  FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++)fputc(v[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  build();
  long long iters=atoll(argv[1]);
  unsigned long long seed=strtoull(argv[2],0,10);
  int tenure=atoi(argv[3]);
  int useInit=atoi(argv[4]);
  int do3=atoi(argv[5]);
  rs^=seed*2654435761ULL+12345;
  static int bestx[N]; long long bestE;
  long long prevE=1LL<<60;
  if(readseq("global_best.txt",bestx)) prevE=energy_x(bestx);
  if(useInit && readseq("cur.txt",x)){ }
  else { for(int i=0;i<N;i++)x[i]=(rnd()&1)?1:-1; }
  setx();
  bestE=energy(); memcpy(bestx,x,sizeof(x));
  long long cur=bestE, lastImp=0;
  long long stag=20000+(long long)rndn(20000);
  int kmin=2,kmax=8;
  for(long long it=1;it<=iters;it++){
    int bi=-1; long long bg=-(1LL<<60);
    for(int i=0;i<N;i++) if(tabu[i]<=it && gain[i]>bg){bg=gain[i];bi=i;}
    if(bi<0){bi=rndn(N);bg=gain[bi];}
    else if(cur-bg<bestE){ for(int i=0;i<N;i++) if(gain[i]>bg){bg=gain[i];bi=i;} }
    cur-=bg; flip(bi);
    tabu[bi]=it+tenure+rndn(tenure+1);
    if(cur<bestE){bestE=cur;memcpy(bestx,x,sizeof(x));lastImp=it;}
    if(it-lastImp>stag){
      memcpy(x,bestx,sizeof(x)); setx(); cur=bestE;
      int k=kmin+rndn(kmax-kmin+1);
      for(int t=0;t<k;t++){
        int i;
        if(rnd()&1){ i=rndn(N); }
        else { /* lowest gain index */
          int li=0; for(int q=0;q<8;q++){int c=rndn(N); if(gain[c]<gain[li])li=c;} i=li;
        }
        cur-=gain[i]; flip(i);
      }
      lastImp=it; stag=20000+(long long)rndn(30000);
      kmax = kmax+1; if(kmax>40)kmax=8;
    }
  }
  memcpy(x,bestx,sizeof(x)); setx();
  long long E=descend2(do3);
  printf("%lld prev=%lld\n",E,prevE);
  FILE*h=fopen("best_ts.txt","a"); for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',h); fputc('\n',h); fclose(h);
  if(E<prevE){ writeseq("global_best.txt",x); writeseq("solution.txt",x); writeseq("cur.txt",x); }
  return 0;
}
