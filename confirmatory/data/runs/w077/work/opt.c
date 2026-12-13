#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}

int x[N+1];
int offs[N+2], Ld[N+1], Ssz;
int *St;
int divlist[651][32], divcnt[651];
int w[N+1];

long long Efull(){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}
  return e;
}

void build_tables(){
  int o=0;
  for(int d=1;d<=N;d++){offs[d]=o;Ld[d]=N/d;o+=Ld[d]+1;}
  offs[N+1]=o; Ssz=o;
  St=malloc(sizeof(int)*Ssz);
  memset(divcnt,0,sizeof(divcnt));
  for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divlist[i][divcnt[i]++]=d;
  for(int m=1;m<=N;m++) w[m]=N/m;
}
void rebuildS(){
  for(int d=1;d<=N;d++){int t=0;int *p=&St[offs[d]];p[0]=0;for(int m=1;m<=Ld[d];m++){t+=x[m*d];p[m]=t;}}
}
long long EfromS(){long long e=0;for(int d=1;d<=N;d++){int*p=&St[offs[d]];for(int m=1;m<=Ld[d];m++)e+=(long long)p[m]*p[m];}return e;}

// incremental flip: returns delta
long long flipdelta(int i){
  int delta=-2*x[i];
  long long de=0;
  for(int k=0;k<divcnt[i];k++){
    int d=divlist[i][k]; int *p=&St[offs[d]]; int m0=i/d;
    for(int m=m0;m<=Ld[d];m++){ de += 2LL*delta*p[m] + 4; p[m]+=delta; }
  }
  x[i]=-x[i];
  return de;
}
// undo flip: same operation
void flip(int i){ flipdelta(i); }

// ---------- prime (completely multiplicative) space ----------
int primes[200], np=0;
int oddlist[200][N+1], oddcnt[200];
int f[N+1], Fp[N+1];
int signp[200];

long long eval_prime(){
  // f from signp
  f[1]=1;
  for(int n=2;n<=N;n++){
    // compute product
    int m=n,v=1;
    for(int j=0;j<np;j++){int p=primes[j]; if((long long)p*p>m)break; if(m%p==0){while(m%p==0){m/=p;v*=signp[j];}}}
    if(m>1){ // m is prime
      int j; for(j=0;j<np;j++) if(primes[j]==m) break; v*=signp[j];
    }
    f[n]=v;
  }
  long long e=0; int t=0;
  for(int m=1;m<=N;m++){t+=f[m]; e+=(long long)w[m]*t*t;}
  return e;
}
void eval_prime_F(){
  f[1]=1;
  for(int n=2;n<=N;n++){
    int m=n,v=1;
    for(int j=0;j<np;j++){int p=primes[j]; if((long long)p*p>m)break; if(m%p==0){while(m%p==0){m/=p;v*=signp[j];}}}
    if(m>1){int j;for(j=0;j<np;j++)if(primes[j]==m)break;v*=signp[j];}
    f[n]=v;
  }
  int t=0;for(int m=1;m<=N;m++){t+=f[m];Fp[m]=t;}
}
long long EfromF(){long long e=0;for(int m=1;m<=N;m++)e+=(long long)w[m]*Fp[m]*Fp[m];return e;}

void save_sol(const char*path,int*seq){
  FILE*fp=fopen(path,"w");for(int i=1;i<=N;i++)fputc(seq[i]>0?'+':'-',fp);fputc('\n',fp);fclose(fp);
}

int main(int argc,char**argv){
  build_tables();
  // primes
  for(int i=2;i<=N;i++){int ok=1;for(int j=2;j*j<=i;j++)if(i%j==0){ok=0;break;}if(ok)primes[np++]=i;}
  int mode=atoi(argv[1]);
  long long bestglobal=1LL<<60; int bestseq[N+1];
  if(mode==1){ // annealing over prime signs
    double T0=atof(argv[2]), T1=atof(argv[3]);
    int iters=atoi(argv[4]);
    int restarts=atoi(argv[5]);
    long long seed=atoll(argv[6]); rngs^=seed*2654435761ULL+12345;
    for(int r=0;r<restarts;r++){
      for(int j=0;j<np;j++) signp[j]=(rnd()<0.5)?1:-1;
      long long e=eval_prime();
      long long beste=e;
      for(int it=0;it<iters;it++){
        double T=T0*pow(T1/T0,(double)it/iters);
        int j=(int)(rnd()*np); if(j>=np)j=np-1;
        signp[j]=-signp[j];
        long long e2=eval_prime();
        long long de=e2-e;
        if(de<=0||rnd()<exp(-(double)de/T)){ e=e2; }
        else signp[j]=-signp[j];
        if(e<beste){beste=e;}
      }
      // local search to local optimum
      int improved=1;
      while(improved){improved=0;
        for(int j=0;j<np;j++){signp[j]=-signp[j];long long e2=eval_prime();if(e2<e){e=e2;improved=1;}else signp[j]=-signp[j];}
      }
      if(e<beste)beste=e;
      if(e<bestglobal){bestglobal=e;memcpy(bestseq+1,f+1,sizeof(int)*N);
        char buf[64];sprintf(buf,"best_prime.txt");save_sol(buf,f);
        printf("restart %d best %lld (global)\n",r,bestglobal);fflush(stdout);}
    }
    printf("FINAL %lld\n",bestglobal);
  } else if(mode==2){ // general annealing from file
    // read initial solution
    FILE*fp=fopen(argv[2],"r"); if(!fp){printf("no file\n");return 1;}
    int c,i=1; while((c=fgetc(fp))!=EOF&&i<=N){if(c=='+'){x[i]=1;i++;}else if(c=='-'){x[i]=-1;i++;}}
    fclose(fp);
    rebuildS();
    long long e=EfromS();
    printf("start E=%lld\n",e);fflush(stdout);
    double T0=atof(argv[3]),T1=atof(argv[4]); int iters=atoi(argv[5]); int rounds=atoi(argv[6]);
    long long seed=atoll(argv[7]); rngs^=seed*2654435761ULL+999;
    for(int r=0;r<rounds;r++){
      for(int it=0;it<iters;it++){
        double T=T0*pow(T1/T0,(double)it/iters);
        int i2=(int)(rnd()*N)+1; if(i2>N)i2=N;
        long long de=flipdelta(i2);
        if(de<=0||rnd()<exp(-(double)de/T)){ e+=de; }
        else { flipdelta(i2); } // undo
        if(e<bestglobal){bestglobal=e;memcpy(bestseq+1,x+1,sizeof(int)*N);save_sol("best_gen.txt",x);printf("round %d it %d E=%lld\n",r,it,e);fflush(stdout);}
      }
      // greedy local search
      int improved=1; int rounds2=0;
      while(improved&&rounds2<20){improved=0;rounds2++;
        for(int i2=1;i2<=N;i2++){long long de=flipdelta(i2);if(de<0){e+=de;improved=1;}else flipdelta(i2);}
      }
      if(e<bestglobal){bestglobal=e;memcpy(bestseq+1,x+1,sizeof(int)*N);save_sol("best_gen.txt",x);printf("round %d afterLS E=%lld\n",r,e);fflush(stdout);}
      printf("round %d E=%lld best=%lld\n",r,e,bestglobal);fflush(stdout);
    }
    printf("FINAL %lld\n",bestglobal);
  }
  return 0;
}
