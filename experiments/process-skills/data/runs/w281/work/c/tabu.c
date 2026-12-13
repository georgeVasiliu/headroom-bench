#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
int K[N+1],off[N+1];
int Qarr[4400]; int *Q[N+1];
int x[N+1]; int g[N+1]; int cst[N+1];
int divs[N+1][24]; int ndiv[N+1];
long long E;
int Sarr[4400]; int *S[N+1];

void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++){Q[d]=Qarr+off[d];S[d]=Sarr+off[d];}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  for(int j=1;j<=N;j++){int c=0;for(int q=0;q<ndiv[j];q++){int d=divs[j][q];c+=K[d]-j/d+1;}cst[j]=c;}
}
void recompute(void){
  E=0; for(int j=1;j<=N;j++)g[j]=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];S[d][m]=t;E+=(long long)t*t;}}
  for(int d=1;d<=N;d++){int s=0;for(int m=K[d];m>=1;m--){s+=S[d][m];Q[d][m]=s;}}
  for(int j=1;j<=N;j++)for(int q=0;q<ndiv[j];q++){int d=divs[j][q];g[j]+=Q[d][j/d];}
}
long long naive(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];e+=(long long)t*t;}}return e;}
void doflip(int j){
  int a=x[j];
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q]; int m0=j/d; int kd=K[d];
    for(int m=1;m<=kd;m++){
      int cnt = kd - (m>m0?m:m0) + 1;
      int dec = 2*a*cnt;
      Q[d][m]-=dec; g[m*d]-=dec;
    }
  }
  x[j]=-a; E += 4LL*cst[j]-4LL*a*(long long)0; /* E updated by caller */
}
int main(int argc,char**argv){
  build(); srand(argc>1?atoi(argv[1]):1);
  long long steps = argc>2?atoll(argv[2]):2000000;
  int tenure = argc>3?atoi(argv[3]):12;
  if(argc>4){FILE*f=fopen(argv[4],"r");char buf[200000];size_t n=fread(buf,1,sizeof(buf)-1,f);fclose(f);int k=0;for(size_t i=0;i<n&&k<N;i++){if(buf[i]=='+')x[++k]=1;else if(buf[i]=='-')x[++k]=-1;}if(k!=N){fprintf(stderr,"badinit\n");return 1;}}
  else for(int j=1;j<=N;j++)x[j]=(rand()&1)?1:-1;
  recompute();
  if(naive()!=E){fprintf(stderr,"MISMATCH %lld %lld\n",E,naive());return 1;}
  int bestx[N+1]; long long best=E; memcpy(bestx,x,sizeof(x));
  static int tabu[N+1]; for(int j=0;j<=N;j++)tabu[j]=0;
  for(long long it=1;it<=steps;it++){
    int bj=-1; long long bd=0;
    for(int j=1;j<=N;j++){
      long long dj = 4LL*cst[j]-4LL*x[j]*g[j];
      if(tabu[j]>it && !(E+dj<best)) continue;
      if(bj<0||dj<bd){bd=dj;bj=j;}
    }
    /* apply */
    int a=x[bj];
    for(int q=0;q<ndiv[bj];q++){
      int d=divs[bj][q]; int m0=bj/d; int kd=K[d];
      for(int m=1;m<=kd;m++){
        int cnt=kd-(m>m0?m:m0)+1; int dec=2*a*cnt;
        Q[d][m]-=dec; g[m*d]-=dec;
      }
    }
    x[bj]=-a; E+=bd; tabu[bj]=it+tenure+(rand()%5);
    if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
    if((it&0xFFFFF)==0){fprintf(stderr,"it %lld E %lld best %lld\n",it,E,best);}
  }
  if(naive()!=E){fprintf(stderr,"MISMATCH2 %lld %lld\n",E,naive());return 1;}
  printf("BEST %lld\n",best);
  FILE*f=fopen("tbest.txt","w");for(int j=1;j<=N;j++)fputc(bestx[j]==1?'+':'-',f);fputc('\n',f);fclose(f);
  return 0;
}
