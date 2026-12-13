#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int N=650; static int *c; static long long C0;
static int x[650],F[650];
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void fields(void){for(int i=0;i<N;i++){long long s=0;const int*ci=c+i*N;for(int j=0;j<N;j++)s+=ci[j]*(long long)x[j];F[i]=(int)s;}}
static long long energy(void){long long E=0;for(int d=1;d<=N;d++){long long t=0;for(int i=d;i<=N;i+=d){t+=x[i-1];E+=t*t;}}return E;}
static inline void doflip(int i){int xi=x[i];const int*ci=c+i*N;for(int j=0;j<N;j++)F[j]-=2*xi*ci[j];x[i]=-xi;}
int main(int argc,char**argv){
  c=malloc(sizeof(int)*(size_t)N*N); memset(c,0,sizeof(int)*(size_t)N*N);
  for(int d=1;d<=N;d++){int n=N/d;for(int i=d;i<=N;i+=d)for(int j=d;j<=N;j+=d){int mx=i>j?i:j;c[(i-1)*N+(j-1)]+=n-mx/d+1;}}
  for(int i=0;i<N;i++)c[i*N+i]=0;
  C0=0;for(int d=1;d<=N;d++){long long n=N/d;C0+=n*(n+1)/2;}
  FILE*fi=fopen(argv[1],"r"); int k=0,ch; while((ch=fgetc(fi))!=EOF&&k<N){if(ch=='+')x[k++]=1;else if(ch=='-')x[k++]=-1;} fclose(fi);
  fields();
  int maxk = argc>2?atoi(argv[2]):2;
  int changed=1;
  while(changed){ changed=0;
    // 1-flip
    int imp=1; while(imp){imp=0;for(int i=0;i<N;i++){if(-4*x[i]*F[i]<0){doflip(i);imp=1;changed=1;}}}
    // 2-flip
    if(maxk>=2){ int bestdE=0,bi=-1,bj=-1;
      for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
        int dE=-4*(x[i]*F[i]+x[j]*F[j])+8*x[i]*x[j]*c[i*N+j];
        if(dE<bestdE){bestdE=dE;bi=i;bj=j;}}
      if(bi>=0){doflip(bi);doflip(bj);changed=1;}
    }
    if(maxk>=3){ int bestdE=0,bi=-1,bj=-1,bk=-1;
      for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
        int p1=-4*(x[i]*F[i]+x[j]*F[j])+8*x[i]*x[j]*c[i*N+j];
        int Fi2=F[i]-2*x[j]*c[i*N+j], Fj2=F[j]-2*x[i]*c[i*N+j];
        for(int l=j+1;l<N;l++){
          int dE=p1-4*x[l]*F[l]+8*(x[i]*x[l]*c[i*N+l]+x[j]*x[l]*c[j*N+l]);
          if(dE<bestdE){bestdE=dE;bi=i;bj=j;bk=l;}}
      }
      if(bi>=0){doflip(bi);doflip(bj);doflip(bk);changed=1;}
    }
  }
  printf("polished E=%lld direct=%lld maxk=%d\n",C0+(long long)({long long s=0;for(int i=0;i<N;i++)s+=(long long)x[i]*F[i];s;}),energy(),maxk);
  FILE*f=fopen(argc>3?argv[3]:"polished.txt","w");for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
