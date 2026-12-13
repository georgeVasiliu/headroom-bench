#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int Ld[N+1],off[N+1],Sarr[8000],Tarr[8000],cnt[N+1];
static int divs[N+1][32],ndiv[N+1];
static signed char x[N+1];
static unsigned short *Amat; /* A_ij for i<j, index */
static int Aidx[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static inline int rndint(int n){return (int)(rnd()%(unsigned)n);}
static long long E;
static long long fullE(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}return e;}
static void initTab(void){
  int tot=1;
  for(int d=1;d<=N;d++){Ld[d]=N/d;off[d]=tot;tot+=Ld[d]+1;}
  for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}
  for(int i=1;i<=N;i++){int c=0;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];c+=Ld[d]-i/d+1;}cnt[i]=c;}
  Amat=malloc(sizeof(unsigned short)*(N+2)*(N+2));
  for(int i=1;i<=N;i++){Aidx[i]=i*(N+1);
    for(int j=i+1;j<=N;j++){
      int g=1;for(int t=0;t<ndiv[i];t++){int d=divs[i][t];if(j%d==0){if(d>g)g=d;}}
      int s=0;for(int t=0;t<ndiv[g];t++){int d=divs[g][t];s+=Ld[d]-j/d+1;}
      Amat[Aidx[i]+j]=s;
    }}
}
#define AA(i,j) (Amat[Aidx[i]+(j)])
static void buildS(void){
  for(int d=1;d<=N;d++){int t=0,o=off[d];
    for(int m=1;m<=Ld[d];m++){t+=x[m*d];Sarr[o+m]=t;}
    t=0;for(int m=Ld[d];m>=1;m--){t+=Sarr[o+m];Tarr[o+m]=t;}}
}
static inline long long delta_of(int i){
  long long P=0;
  for(int t=0;t<ndiv[i];t++){int d=divs[i][t];P+=Tarr[off[d]+i/d];}
  return 4LL*(cnt[i]-(long long)x[i]*P);
}
static inline void doflip(int i){
  int v=x[i];
  for(int t=0;t<ndiv[i];t++){
    int d=divs[i][t],k=i/d,o=off[d],L=Ld[d];
    for(int m=k;m<=L;m++)Sarr[o+m]-=2*v;
    int tt=0;
    for(int m=L;m>=1;m--){tt+=Sarr[o+m];Tarr[o+m]=tt;}
  }
  x[i]=-v;
}
static long long dlt[N+1];
static void alldeltas(void){for(int i=1;i<=N;i++)dlt[i]=delta_of(i);}
static void descent1(void){
  alldeltas();
  while(1){
    long long bd=0;int bi=-1;
    for(int i=1;i<=N;i++)if(dlt[i]<bd){bd=dlt[i];bi=i;}
    if(bi<0)break;
    E+=bd;doflip(bi);alldeltas();
  }
}
static void descent2(void){
  while(1){
    alldeltas();
    long long bd=0;int bi=-1,bj=-1;
    for(int i=1;i<=N;i++){
      long long di=dlt[i];
      if(di>=bd+0) { /* still need pairs */ }
      for(int j=i+1;j<=N;j++){
        long long c=8LL*AA(i,j);
        long long v=di+dlt[j]+(x[i]==x[j]?c:-c);
        if(v<bd){bd=v;bi=i;bj=j;}
      }
    }
    if(bi<0)break;
    E+=dlt[bi];doflip(bi);
    E+=delta_of(bj);doflip(bj);
    descent1();
  }
}
static char best[N+1]; static long long bestE=1LL<<60;
static const char*outp="/work/sol_a.txt";
static void savebest(void){FILE*f=fopen(outp,"w");for(int i=1;i<=N;i++)fputc(best[i]==1?'+':'-',f);fputc('\n',f);fclose(f);}
static void load(const char*p){FILE*f=fopen(p,"r");int c,i=1;while((c=fgetc(f))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);}
int main(int argc,char**argv){
  initTab();
  rs=(argc>1?strtoull(argv[1],0,10):1)*6364136223846793005ULL+1442695040888963407ULL;
  double t_end=argc>2?atof(argv[2]):20.0;
  int kmax=argc>3?atoi(argv[3]):12;
  if(argc>4)outp=argv[4];
  const char*initf=argc>5?argv[5]:0;
  clock_t c0=clock();
  if(initf)load(initf); else for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
  buildS();E=fullE();descent1();
  bestE=E;memcpy(best,x,sizeof(x));savebest();
  printf("init local=%lld\n",E);fflush(stdout);
  long long it=0,nimp=0;
  while(1){
    double el=(double)(clock()-c0)/CLOCKS_PER_SEC;
    if(el>t_end)break;
    memcpy(x,best,sizeof(x));buildS();E=bestE;
    int k=1+rndint(kmax);
    for(int t=0;t<k;t++){int i=1+rndint(N);E+=delta_of(i);doflip(i);}
    descent1();
    if(E<bestE){
      descent2();
      if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));savebest();nimp=0;
        printf("it=%lld t=%.1f E=%lld\n",it,el,bestE);fflush(stdout);}
    }
    it++;
  }
  memcpy(x,best,sizeof(x));buildS();E=fullE();descent1();descent2();descent1();
  if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));savebest();}
  printf("FINAL %lld\n",bestE);
  return 0;
}
