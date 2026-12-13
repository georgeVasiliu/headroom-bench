#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int A[N][N];
static int x[N], gain[N];
static int L[N+1];
static long long energy_x(int*v){long long E=0;for(int d=1;d<=N;d++){long long t=0;for(int i=d-1;i<N;i+=d){t+=v[i];E+=t*t;}}return E;}
static void build(){for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){int a=i,b=j;while(b){int t=a%b;a=b;b=t;}int g=a;int s=0,mx=i>j?i:j;
    for(int d=1;d<=g;d++)if(g%d==0)s+=L[d]-mx/d+1;A[j-1][i-1]=s;}}
static void setx(){for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s+=A[j][i]*x[j];gain[i]=4*x[i]*s-4*A[i][i];}}
static inline void flip(int i){int og=gain[i];x[i]=-x[i];int xi=x[i];
  for(int j=0;j<N;j++)if(j!=i)gain[j]+=8*x[j]*xi*A[j][i];gain[i]=-og;}
static int readseq(const char*fn,int*v){FILE*f=fopen(fn,"r");if(!f)return 0;char buf[8192];int ok=0;
  while(fgets(buf,8192,f)){int k=0;for(char*p=buf;p&&*p;p++){if(*p=='+'||*p=='-'){v[k++]=(*p=='+')?1:-1;if(k==N)break;}}if(k==N){ok=1;break;}}fclose(f);return ok;}
static void writeseq(const char*fn,int*v){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(v[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  build();
  int maxr=atoi(argv[1]);
  if(!readseq("global_best.txt",x))return 1;
  long long E0=energy_x(x);
  setx();
  int rounds=0;
  while(rounds<maxr){
    int imp=0;
    for(int i=0;i<N;i++)if(gain[i]>0){flip(i);imp=1;}
    if(imp){rounds++;continue;}
    /* exhaustive 3-flip */
    int bi=-1,bj=-1,bk=-1; long long bg=0;
    for(int i=0;i<N;i++){
      for(int j=i+1;j<N;j++){
        long long g2=(long long)gain[i]+gain[j]-8LL*A[j][i]*x[i]*x[j];
        /* need g2 + gain_k - 8 A_ki xi xk - 8 A_kj xj xk > bg */
        for(int k=j+1;k<N;k++){
          long long g=g2+gain[k]-8LL*A[k][i]*x[i]*x[k]-8LL*A[k][j]*x[j]*x[k];
          if(g>bg){bg=g;bi=i;bj=j;bk=k;}
        }
      }
    }
    if(bi>=0){flip(bi);flip(bj);flip(bk);rounds++;}
    else break;
  }
  /* final 1-flip descent */
  for(int i=0;i<N;i++)if(gain[i]>0)flip(i);
  long long E=energy_x(x);
  printf("E=%lld (was %lld) rounds=%d\n",E,E0,rounds);
  if(E<E0){writeseq("global_best.txt",x);writeseq("solution.txt",x);writeseq("cur.txt",x);}
  return 0;
}
