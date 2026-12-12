#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
#define SZ 5200
int K[N+1],off[N+1];
int S[SZ], x[N+1], bestx[N+1], savex[N+1];
int divs[N+1][24], ndiv[N+1];
long long E,best;
static unsigned long long rs=12345;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
}
long long calcE(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];e+=(long long)t*t;}}return e;}
/* greedy pass from j0; returns new energy. p = noise prob per-mille */
long long pass(int j0,int p){
  long long e=0;
  /* fill prefix S and prefix energy */
  for(int d=1;d<=N;d++){
    int t=0;int km=K[d];
    int lim=(j0-1)/d;
    for(int m=1;m<=lim;m++){t+=x[m*d];S[off[d]+m]=t;e+=(long long)t*t;}
  }
  for(int j=j0;j<=N;j++){
    int s=0;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;if(m>1)s+=S[off[d]+m-1];}
    int v;
    if(p>0 && (int)(xr()%1000)<p) v=(xr()&1)?1:-1;
    else if(s>0)v=-1; else if(s<0)v=1; else v=(xr()&1)?1:-1;
    x[j]=v;
    for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int m=j/d;int t=(m==1?0:S[off[d]+m-1])+v;S[off[d]+m]=t;e+=(long long)t*t;}
  }
  return e;
}
int main(int argc,char**argv){
  build();
  rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+31:31;
  long long restarts=argc>2?atoll(argv[2]):1000;
  long long lnsit=argc>3?atoll(argv[3]):1000000;
  int p=argc>4?atoi(argv[4]):0;
  const char* init=argc>5&&argv[5][0]?argv[5]:0; const char* out=argc>6?argv[6]:"obest.txt";
  best=1LL<<60;
  if(init){FILE*f=fopen(init,"r");if(!f)return 1;char buf[200000];size_t n=fread(buf,1,sizeof(buf)-1,f);fclose(f);int k=0;for(size_t i=0;i<n&&k<N;i++){if(buf[i]=='+')x[++k]=1;else if(buf[i]=='-')x[++k]=-1;}if(k!=N)return 1;
    best=calcE();memcpy(bestx,x,sizeof(x));}
  for(long long r=0;r<restarts;r++){
    long long e=pass(1,p);
    if(e<best){best=e;memcpy(bestx,x,sizeof(x));}
  }
  memcpy(x,bestx,sizeof(x));E=best;
  fprintf(stderr,"after restarts best %lld\n",best);
  for(long long it=0;it<lnsit;it++){
    int j0=1+rnd(N);
    memcpy(savex+j0,x+j0,(N+1-j0)*sizeof(int));
    long long e2=pass(j0,p);
    if(e2<=E){E=e2;if(E<best){best=E;memcpy(bestx,x,sizeof(x));}}
    else memcpy(x+j0,savex+j0,(N+1-j0)*sizeof(int));
  }
  fprintf(stderr,"after lns best %lld\n",best);
  memcpy(x,bestx,sizeof(x));E=best;
  int improved=1;
  while(improved){
    improved=0;
    for(int t=0;t<N;t++){
      int j0=1+((t*7+3)%N);
      memcpy(savex+j0,x+j0,(N+1-j0)*sizeof(int));
      long long e2=pass(j0,p);
      if(e2<E){E=e2;improved=1;if(E<best){best=E;memcpy(bestx,x,sizeof(x));}}
      else memcpy(x+j0,savex+j0,(N+1-j0)*sizeof(int));
    }
  }
  printf("BEST %lld\n",best);
  FILE*f=fopen(out,"w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
