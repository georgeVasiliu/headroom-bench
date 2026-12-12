#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
#define W (N+1)
static int C[W*W];
static int x[W];
static long long h[W], d[W];
static long long E,Ei;
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int bestx[W]; static long long bestE;
static void buildC(){
  memset(C,0,sizeof C);
  for(int dd=1;dd<=N;dd++){int K=N/dd;
    for(int a=1;a<=K;a++){C[a*dd*W+a*dd]+=K-a+1;
      for(int b=a+1;b<=K;b++){int v=K-b+1;C[a*dd*W+b*dd]+=v;C[b*dd*W+a*dd]+=v;}}}
  Ei=0;for(int i=1;i<=N;i++)Ei+=C[i*W+i];
}
static void computeAll(){
  for(int i=1;i<=N;i++){long long s=0;int*o=C+i*W;for(int j=1;j<=N;j++)if(j!=i)s+=(long long)o[j]*x[j];h[i]=s;d[i]=-4LL*x[i]*s;}
  long long f=0;for(int i=1;i<=N;i++){int*o=C+i*W;for(int j=i+1;j<=N;j++)f+=(long long)o[j]*x[i]*x[j];}
  E=Ei+2*f;
}
static long long directE(){long long e=0,t;for(int dd=1;dd<=N;dd++){t=0;for(int i=dd;i<=N;i+=dd){t+=x[i];e+=t*t;}}return e;}
static inline void flip(int i){
  int xi=x[i]; long long dd=d[i]; E+=dd; x[i]=-xi;
  int*o=C+i*W; long long c=-2LL*xi;
  for(int j=1;j<=N;j++){ h[j]+=c*(long long)o[j]; d[j]=-4LL*x[j]*h[j]; }
  d[i]=-dd;
}
static void descend1(){
  for(;;){ long long bv=0;int bi=-1;
    for(int i=1;i<=N;i++)if(d[i]<bv){bv=d[i];bi=i;}
    if(bi<0)return; flip(bi);}
}
static int descend2(){
  int did=0;
  for(;;){ long long bv=0;int bi=-1,bj=-1;
    for(int i=1;i<=N;i++){ int*o=C+i*W; long long di=d[i]; long long s=8LL*x[i];
      for(int j=i+1;j<=N;j++){ long long v=di+d[j]+s*(long long)o[j]*x[j]; if(v<bv){bv=v;bi=i;bj=j;} } }
    if(bi<0)return did;
    flip(bi);flip(bj);did=1;
  }
}
static void save(){FILE*g=fopen("best_d.txt","w");for(int i=1;i<=N;i++)fputc(x[i]==1?'+':'-',g);fputc('\n',g);fclose(g);}
int main(int argc,char**argv){
  rs=88172645463325252ULL ^ ((unsigned long long)(argc>1?atoi(argv[1]):1)*2654435761ULL);
  double tl=argc>2?atof(argv[2]):30.0;
  buildC();
  const char*fn=argc>3?argv[3]:"best_q.txt";
  FILE*f=fopen(fn,"r");char buf[8192];int n=0;
  while(fgets(buf,sizeof buf,f)){for(char*p=buf;*p;p++)if(*p=='+'||*p=='-'){n++;x[n]=(*p=='+')?1:-1;if(n==N)break;}}
  fclose(f);
  computeAll();
  if(directE()!=E){printf("MISMATCH\n");return 1;}
  bestE=E;memcpy(bestx,x,sizeof x);
  fprintf(stderr,"start %lld\n",E);
  clock_t t0=clock();
  long long it=0,noimp=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    int q=1+(int)(rnd()%14);
    for(int k=0;k<q;k++)flip(1+(int)(rnd()%N));
    descend1(); descend2(); descend1();
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof x);save();noimp=0;
      fprintf(stderr,"E=%lld it=%lld t=%.1f\n",bestE,it,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    else {noimp++; memcpy(x,bestx,sizeof x);computeAll();
      if(noimp%400==0){ // random restart
        for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1; computeAll(); }
    }
  }
  fprintf(stderr,"best %lld direct %lld iters %lld\n",bestE,directE(),it);
  return 0;
}
