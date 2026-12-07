import subprocess, sys, os
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#define N 650
#define M (N/2)
#define L (M+3)
#define MAXS 400000
static long long energy(signed char*y){long long E=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=y[i];E+=(long long)t*t;}}return E;}
static int hist[MAXS];
int main(int argc,char**argv){
  int B=atoi(argv[1]); int R=atoi(argv[2]); int T[64]; T[0]=T[1]=0;T[2]=atoi(argv[3]);T[3]=atoi(argv[4]);T[4]=atoi(argv[5]);for(int k=5;k<64;k++)T[k]=T[4]*k*k/16; unsigned seed=atoi(argv[6]); const char*path=argv[7]; int wa=4*R, wb=1; srand(seed); int n0=atoi(argv[8]),A=atoi(argv[9]); int*cN=malloc(sizeof(int)*2*B);
  signed char*cur=calloc((size_t)B*L,1),*cur2=calloc((size_t)B*L,1);
  int*E=calloc(B,sizeof(int)),*E2=calloc(B,sizeof(int));int*H=calloc(B,sizeof(int)),*H2=calloc(B,sizeof(int));
  int*cE=malloc(sizeof(int)*2*B),*cH=malloc(sizeof(int)*2*B);
  int**par=malloc(sizeof(int*)*(N+1));
  int nb=1; int divs[64];
  for(int n=1;n<=N;n++){
    int nd=0;for(int d=1;d<=n&&d<=M;d++)if(n%d==0)divs[nd++]=d;
    int konst=0;for(int d=M+1;d<=n;d++)if(n%d==0)konst++;
    int nc=2*nb; int mn=1<<30,mx=-(1<<30);
    for(int b=0;b<nb;b++){
      signed char*cu=cur+(size_t)b*L;
      for(int si=0;si<2;si++){
        int sg=si?1:-1;
        int dE=konst,dH=0;
        for(int k=0;k<nd;k++){int d=divs[k];int o=cu[d],v=o+sg;dE+=v*v;int rn=N/d-n/d; int ro=rn+1; dH-=T[abs(o)]*(ro<R?ro:R); dH+=T[abs(v)]*(rn<R?rn:R);}
        int i=2*b+si;cE[i]=E[b]+dE;cH[i]=H[b]+dH;cN[i]=(n<=n0&&A>0)?rand()%A:0;
        if(n==1&&si==0){cE[i]=1<<20;}
        int sc=(wa*cE[i]+wb*cH[i]+cN[i]);if(sc<mn)mn=sc;if(sc>mx&&cE[i]<(1<<20))mx=sc;
      }
    }
    int thr=mx+1,room=0,tie=0,R2=0;
    if(nc>B){
      R2=mx-mn+1;if(R2>MAXS){printf("range too big\n");return 1;}
      memset(hist,0,sizeof(int)*(size_t)R2);
      for(int i=0;i<nc;i++){int sc=(wa*cE[i]+wb*cH[i]+cN[i]);if(sc<=mx)hist[sc-mn]++;}
      int acc=0,k=0;while(k<R2&&acc+hist[k]<=B){acc+=hist[k];k++;}
      thr=mn+k;room=B-acc;tie=(k<R2)?hist[k]:0;
    }
    par[n]=malloc(sizeof(int)*(nc<B?nc:B));
    int o=0;
    for(int i=0;i<nc&&o<B;i++){
      int sc=(wa*cE[i]+wb*cH[i]+cN[i]);
      if(sc>mx)continue;
      if(sc<thr){} else if(sc==thr&&room>0){ if((int)(rand()%tie)<room){room--;tie--;} else {tie--;continue;} } else continue;
      int b=i>>1,sg=(i&1)?1:-1;
      signed char*dst=cur2+(size_t)o*L;
      memcpy(dst,cur+(size_t)b*L,L);
      for(int k=0;k<nd;k++)dst[divs[k]]+=sg;
      E2[o]=cE[i];H2[o]=cH[i];par[n][o]=i;o++;
    }
    nb=o;
    signed char*t=cur;cur=cur2;cur2=t;int*te=E;E=E2;E2=te;te=H;H=H2;H2=te;
  }
  int bi=0;for(int i=1;i<nb;i++)if(E[i]<E[bi])bi=i;
  static signed char y[N+1];
  {int idx=bi;for(int n=N;n>=1;n--){int i=par[n][idx];y[n]=(i&1)?1:-1;idx=i>>1;}}
  long long chk=energy(y);
  long long gE=1LL<<60;
  {FILE*f=fopen(path,"r");if(f){signed char g[N+1];int cc,k=0;while((cc=fgetc(f))!=EOF){if(cc=='+'||cc=='-'){if(k<N)g[++k]=cc=='+'?1:-1;}}fclose(f);if(k==N)gE=energy(g);}}
  printf("B=%d R=%d T=%d,%d,%d seed=%u n0=%d A=%d best E=%d chk=%lld (prev %lld) t=%.1f\n",B,R,T[2],T[3],T[4],seed,n0,A,E[bi],chk,gE,(double)clock()/CLOCKS_PER_SEC);
  if(chk<gE){FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(y[i]>0?'+':'-',f);fputc('\n',f);fclose(f);printf("  saved\n");}
  return 0;
}
'''
open(os.path.join(D, 'beam4.c'), 'w').write(SRC)
r = subprocess.run(['gcc', '-O2', '-march=native', '-o', os.path.join(D, 'beam4'), os.path.join(D, 'beam4.c')], capture_output=True, text=True); r.stderr=""
print(r.stdout, r.stderr)
if r.returncode == 0:
    for spec in sys.argv[1:]:
        a = spec.split(',')
        sys.stdout.flush()
        subprocess.run([os.path.join(D, 'beam4')] + a[:6] + [os.path.join(D, 'solution.txt')] + a[6:])
