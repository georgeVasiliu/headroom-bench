#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <pthread.h>
#define N 23
typedef long long ll;
static ll gbest=-1; static int gbestM[N][N]; static pthread_mutex_t gmtx=PTHREAD_MUTEX_INITIALIZER;

static ll exact_det(const int A[N][N]){
  static __int128 a[N][N];
  int i,j,k; int sign=1; __int128 prev=1;
  for(i=0;i<N;i++)for(j=0;j<N;j++)a[i][j]=A[i][j];
  for(k=0;k<N-1;k++){
    if(a[k][k]==0){int p=-1;for(i=k+1;i<N;i++)if(a[i][k]!=0){p=i;break;}
      if(p<0)return 0;
      for(j=0;j<N;j++){__int128 t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}
      sign=-sign;}
    for(i=k+1;i<N;i++)for(j=k+1;j<N;j++)
      a[i][j]=(a[i][j]*a[k][k]-a[i][k]*a[k][j])/prev;
    prev=a[k][k];
  }
  return (ll)(a[N-1][N-1]*sign);
}
static int invdet(const int A[N][N],double out[N][N],double*detout){
  double a[N][2*N],t; int i,j,k,p;
  for(i=0;i<N;i++){for(j=0;j<N;j++)a[i][j]=(double)A[i][j];for(j=0;j<N;j++)a[i][N+j]=(i==j)?1.0:0.0;}
  double d=1.0; int sign=1;
  for(k=0;k<N;k++){
    p=-1;double bv=1e-9;
    for(i=k;i<N;i++){double v=fabs(a[i][k]);if(v>bv){bv=v;p=i;}}
    if(p<0)return 0;
    if(p!=k){for(j=0;j<2*N;j++){t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;}sign=-sign;}
    d*=a[k][k];
    t=a[k][k];
    for(j=0;j<2*N;j++)a[k][j]/=t;
    for(i=0;i<N;i++){if(i==k)continue;double f=a[i][k];if(f!=0.0)for(j=0;j<2*N;j++)a[i][j]-=f*a[k][j];}
  }
  for(i=0;i<N;i++)for(j=0;j<N;j++)out[i][j]=a[i][N+j];
  *detout=d*sign;
  return 1;
}
static void savebest(ll v,const int B[N][N]){
  char name[128]; FILE*f;
  sprintf(name,"sol_%lld.txt",v);
  f=fopen(name,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",B[i][j]);fprintf(f,"\n");}
  fclose(f);
  sprintf(name,"best_%ld.txt",(long)pthread_self());
  f=fopen(name,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",B[i][j]);fprintf(f,"\n");}
  fclose(f);
}
typedef struct{ double tlim; unsigned long long seed; } arg_t;
static void* worker(void*pa){
  arg_t*A=(arg_t*)pa; double tlim=A->tlim; unsigned long long rs=A->seed;
  if(rs==0)rs=0x9E3779B97F4A7C15ULL;
  int M[N][N]; double invm[N][N],dcur;
  double t0=0; {struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);t0=t.tv_sec+1e-9*t.tv_nsec;}
  long iters=0;
#define RND (rs^=rs<<13, rs^=rs>>7, rs^=rs<<17, rs)
#define RNDI(n) ((int)(RND%(unsigned)(n)))
  int tabu[N][N];
  double maxtime=t0+tlim;
  while(1){
    double tn; {struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);tn=t.tv_sec+1e-9*t.tv_nsec;}
    if(tn>maxtime)break;
    /* random init */
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)M[i][j]=(i==j)?0:((RND&1)?1:-1);
    if(!invdet(M,invm,&dcur))continue;
    memset(tabu,0,sizeof(tabu));
    int bestlocal=-1; int Mloc[N][N]; double bestabs=0;
    double restartat=tn+2.0+0.001*0;
    int sincecheck=0;
    for(long it=1;;it++){
      /* evaluate all moves */
      double babs=-1; int bi=-1,bj=-1;
      for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j){
        double nd=dcur*(1.0-2.0*(double)M[i][j]*invm[j][i]);
        double a=fabs(nd);
        int isT = tabu[i][j]>(int)it;
        if(isT && a<=bestabs)continue;
        if(a>babs){babs=a;bi=i;bj=j;}
      }
      if(bi<0){break;}
      /* apply */
      {
        int i=bi,j=bj;
        double delta=-2.0*(double)M[i][j];
        double u[N],v[N],den; int k,l;
        for(k=0;k<N;k++)u[k]=invm[k][i];
        for(l=0;l<N;l++)v[l]=invm[j][l];
        den=1.0+delta*invm[j][i];
        double fac=delta/den;
        for(k=0;k<N;k++){double uk=u[k]*fac;for(l=0;l<N;l++)invm[k][l]-=uk*v[l];}
        dcur*=den; M[i][j]=-M[i][j];
        tabu[i][j]=(int)it+4+RNDI(8);
      }
      if(++sincecheck>=64){
        sincecheck=0;
        double d;
        if(!invdet(M,invm,&d)){break;}
        dcur=d;
        ll v=exact_det(M); if(v<0)v=-v;
        if(v>bestabs){bestabs=(double)v;bestlocal=1;}
        if(v>gbest){
          pthread_mutex_lock(&gmtx);
          if(v>gbest){gbest=v;memcpy(gbestM,M,sizeof(M));savebest(v,M);
            fprintf(stderr,"[%lu] new best %lld  (%.6f*22^11.5) t=%.1f\n",(unsigned long)pthread_self(),v,(double)v/pow(22.0,11.5),tn-t0);}
          pthread_mutex_unlock(&gmtx);
        }
      }
      iters++;
      if((it%2000)==0){
        double tt; struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);tt=t.tv_sec+1e-9*t.tv_nsec;
        if(tt>maxtime)break;
        /* stagnation restart from global best occasionally */
        if(it%8000==0){
          pthread_mutex_lock(&gmtx); memcpy(M,gbestM,sizeof(M)); pthread_mutex_unlock(&gmtx);
          for(int q=0;q<6;q++){int i=RNDI(N),j=RNDI(N);while(j==i)j=RNDI(N);M[i][j]=-M[i][j];}
          double d; if(!invdet(M,invm,&d))break; dcur=d;
        }
      }
    }
    (void)bestlocal; (void)Mloc; (void)restartat; (void)iters;
  }
  return NULL;
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):30.0;
  int nt=argc>2?atoi(argv[2]):2;
  unsigned long long s0=argc>3?strtoull(argv[3],0,10):12345;
  pthread_t th[64]; arg_t ar[64];
  for(int i=0;i<nt;i++){ar[i].tlim=tlim;ar[i].seed=s0+i*7919ULL+1;pthread_create(&th[i],NULL,worker,&ar[i]);}
  for(int i=0;i<nt;i++)pthread_join(th[i],NULL);
  printf("FINAL best %lld\n",gbest);
  return 0;
}
