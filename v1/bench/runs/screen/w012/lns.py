import subprocess, sys, os
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#define N 650
#define M (N/2)
#define L (M+3)
#define MAXS 200000
static long long energy(signed char*y){long long E=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=y[i];E+=(long long)t*t;}}return E;}
static int hist[MAXS];
static int sufA[M+1][N+2];
static signed char x[N+1],y[N+1];
int main(int argc,char**argv){
  int B=atoi(argv[1]); double tlim=atof(argv[2]); unsigned seed=atoi(argv[3]); const char*path=argv[4]; int maxfail=atoi(argv[5]);
  srand(seed);
  {FILE*f=fopen(path,"r");int cc,k=0;while((cc=fgetc(f))!=EOF){if(cc=='+'||cc=='-'){if(k<N)x[++k]=cc=='+'?1:-1;}}fclose(f);if(k!=N)return 1;}
  long long E0=energy(x); printf("start E=%lld\n",E0);
  signed char*cur=calloc((size_t)B*L,1),*cur2=calloc((size_t)B*L,1);
  int*S=calloc(B,sizeof(int)),*S2=calloc(B,sizeof(int));
  int*cS=malloc(sizeof(int)*2*B);
  int**par=malloc(sizeof(int*)*(N+1));
  int fail=0,pass=0;
  while(fail<maxfail&&(double)clock()/CLOCKS_PER_SEC<tlim){
    for(int d=1;d<=M;d++){int K=N/d;static int s[N+2];int t=0;for(int m=1;m<=K;m++){t+=x[m*d];s[m]=t;}sufA[d][K+1]=0;for(int m=K;m>=1;m--)sufA[d][m]=sufA[d][m+1]+s[m];}
    int nb=1; int divs[64]; memset(cur,0,L); S[0]=(int)E0;
    for(int n=1;n<=N;n++){
      int nd=0;for(int d=1;d<=n&&d<=M;d++)if(n%d==0)divs[nd++]=d;
      int nc=2*nb; int mn=1<<30;
      int Dl=-2*x[n];
      for(int b=0;b<nb;b++){
        signed char*cu=cur+(size_t)b*L;
        int ds=0;
        for(int k=0;k<nd;k++){int d=divs[k];int m=n/d;int cnt=N/d-m+1;ds+=2*Dl*(sufA[d][m]+cnt*cu[d])+4*cnt;}
        cS[2*b]=S[b];cS[2*b+1]=S[b]+ds;
        if(cS[2*b]<mn)mn=cS[2*b]; if(cS[2*b+1]<mn)mn=cS[2*b+1];
      }
      int thr=mn+MAXS,room=0,tie=0;
      if(nc>B){
        memset(hist,0,sizeof(hist));
        for(int i=0;i<nc;i++){int sc=cS[i]-mn;if(sc<MAXS)hist[sc]++;}
        int acc=0,k=0;while(k<MAXS&&acc+hist[k]<=B){acc+=hist[k];k++;}
        thr=mn+k;room=B-acc;tie=(k<MAXS)?hist[k]:0;
      }
      par[n]=malloc(sizeof(int)*(nc<B?nc:B));
      int o=0;
      for(int i=0;i<nc&&o<B;i++){
        int sc=cS[i];
        if(sc<thr){} else if(sc==thr&&room>0&&tie>0){ if((int)(rand()%tie)<room){room--;tie--;} else {tie--;continue;} } else continue;
        int b=i>>1;
        signed char*dst=cur2+(size_t)o*L;
        memcpy(dst,cur+(size_t)b*L,L);
        if(i&1)for(int k=0;k<nd;k++)dst[divs[k]]+=Dl;
        S2[o]=sc;par[n][o]=i;o++;
      }
      nb=o;
      signed char*t=cur;cur=cur2;cur2=t;int*te=S;S=S2;S2=te;
    }
    int bi=0;for(int i=1;i<nb;i++)if(S[i]<S[bi])bi=i;
    memcpy(y,x,sizeof(x));
    {int idx=bi;for(int n=N;n>=1;n--){int i=par[n][idx];if(i&1)y[n]=-y[n];idx=i>>1;free(par[n]);}}
    long long chk=energy(y);
    printf("pass %d best S=%d chk=%lld t=%.1f\n",pass,S[bi],chk,(double)clock()/CLOCKS_PER_SEC);fflush(stdout);
    if(chk<E0){E0=chk;memcpy(x,y,sizeof(x));FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);fail=0;}
    else fail++;
    pass++;
  }
  printf("final E=%lld\n",E0);
  return 0;
}
'''
open(os.path.join(D, 'lns.c'), 'w').write(SRC)
r = subprocess.run(['gcc', '-O2', '-march=native', '-o', os.path.join(D, 'lns'), os.path.join(D, 'lns.c')], capture_output=True, text=True)
print(r.stdout, r.stderr[-1500:])
if r.returncode == 0:
    a = sys.argv[1:]
    sys.stdout.flush()
    subprocess.run([os.path.join(D, 'lns'), a[0], a[1], a[2], os.path.join(D, 'solution.txt'), a[3]])
