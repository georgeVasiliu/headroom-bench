import subprocess, sys, os
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define N 650
#define L (N+1)
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double urnd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long energy(signed char*y){long long E=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=y[i];E+=(long long)t*t;}}return E;}
typedef struct{double sc;int par;int sg;int E;double H;}Ch;
static int cmp(const void*a,const void*b){double x=((const Ch*)a)->sc,y=((const Ch*)b)->sc;return x<y?-1:x>y;}
int main(int argc,char**argv){
  int B=atoi(argv[1]); double c=atof(argv[2]); double noise=atof(argv[3]); unsigned long long seed=atoll(argv[4]); const char*path=argv[5];
  double p=atof(argv[6]);
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  signed char*seq=calloc((size_t)B*L,1),*seq2=calloc((size_t)B*L,1),*cur=calloc((size_t)B*L,1),*cur2=calloc((size_t)B*L,1);
  int*E=calloc(B,sizeof(int)),*E2=calloc(B,sizeof(int));double*H=calloc(B,sizeof(double)),*H2=calloc(B,sizeof(double));
  Ch*ch=malloc(sizeof(Ch)*2*B);
  int nb=1; int divs[64];
  for(int n=1;n<=N;n++){
    int nd=0;for(int d=1;d<=n;d++)if(n%d==0)divs[nd++]=d;
    int nc=0;
    for(int b=0;b<nb;b++){
      signed char*cu=cur+(size_t)b*L;
      for(int sg=-1;sg<=1;sg+=2){
        if(n==1&&sg==-1)continue;
        int dE=0;double dH=0;
        for(int k=0;k<nd;k++){int d=divs[k];int o=cu[d],v=o+sg;dE+=v*v;dH-=pow(abs(o),p);if(n+d<=N)dH+=pow(abs(v),p);}
        Ch*q=&ch[nc++];q->par=b;q->sg=sg;q->E=E[b]+dE;q->H=H[b]+c*dH;q->sc=q->E+q->H+noise*urnd();
      }
    }
    if(nc>B){qsort(ch,nc,sizeof(Ch),cmp);nc=B;}
    for(int i=0;i<nc;i++){
      int b=ch[i].par;
      memcpy(seq2+(size_t)i*L,seq+(size_t)b*L,n);memcpy(cur2+(size_t)i*L,cur+(size_t)b*L,L);
      seq2[(size_t)i*L+n]=ch[i].sg;
      for(int k=0;k<nd;k++)cur2[(size_t)i*L+divs[k]]+=ch[i].sg;
      E2[i]=ch[i].E;H2[i]=ch[i].H;
    }
    nb=nc;
    signed char*t=seq;seq=seq2;seq2=t;t=cur;cur=cur2;cur2=t;int*te=E;E=E2;E2=te;double*th=H;H=H2;H2=th;
  }
  int bi=0;for(int i=1;i<nb;i++)if(E[i]<E[bi])bi=i;
  long long chk=energy(seq+(size_t)bi*L);
  long long gE=1LL<<60;
  {FILE*f=fopen(path,"r");if(f){signed char g[L];int cc,k=0;while((cc=fgetc(f))!=EOF){if(cc=='+'||cc=='-'){if(k<N)g[++k]=cc=='+'?1:-1;}}fclose(f);if(k==N)gE=energy(g);}}
  printf("B=%d c=%g p=%g noise=%g best E=%d chk=%lld (prev %lld) t=%.1f\n",B,c,p,noise,E[bi],chk,gE,(double)clock()/CLOCKS_PER_SEC);
  if(chk<gE){FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(seq[(size_t)bi*L+i]>0?'+':'-',f);fputc('\n',f);fclose(f);printf("  saved\n");}
  return 0;
}
'''
open(os.path.join(D, 'beam.c'), 'w').write(SRC)
r = subprocess.run(['gcc', '-O2', '-march=native', '-o', os.path.join(D, 'beam'), os.path.join(D, 'beam.c'), '-lm'], capture_output=True, text=True)
print(r.stdout, r.stderr)
if r.returncode == 0:
    B = sys.argv[1]
    for spec in sys.argv[2:]:
        c, p, noise = spec.split(',')
        sys.stdout.flush()
        subprocess.run([os.path.join(D, 'beam'), B, c, noise, '1', os.path.join(D, 'solution.txt'), p])
