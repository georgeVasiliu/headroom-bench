#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int n=N;
static signed char a[N], b[3*N+10];
static int C[N], T[N], tabu[N];
static signed char best[N]; static int bestE=1<<30;
static inline uint64_t rnd(uint64_t*s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static inline int rn(uint64_t*s,int m){return (int)((rnd(s)>>33)%(uint32_t)m);}
static void setup(){ memset(b,0,sizeof b); for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];C[k]=s;}
  for(int j=0;j<n;j++){int s=0;for(int k=1;k<n;k++){ if(j+k<n&&j-k>=0) s+=b[n+j+k]*b[n+j-k]; } T[j]=s;}
}
static int energy(){int E=0;for(int k=1;k<n;k++)E+=C[k]*C[k];return E;}
static void savebest(const char*fn){FILE*f=fopen(fn,"w");if(!f)return;for(int i=0;i<n;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void flip(int j){ int aj=a[j],base=n+j;
  for(int k=1;k<n;k++){int t=b[base+k]+b[base-k];C[k]-=2*aj*t;}
  a[j]=-aj;b[base]=-aj;
  for(int jj=0;jj<n;jj++){ if(jj!=j){ int o=2*jj-j; if(o>=0&&o<n) T[jj]-=2*a[j]*a[o]; } }
  /* careful: a[j] already flipped; recompute properly below */
}
/* safer: recompute T incrementally using old value */
static void flip2(int j){ int oldaj=a[j],base=n+j;
  for(int k=1;k<n;k++){int t=b[base+k]+b[base-k];C[k]-=2*oldaj*t;}
  a[j]=-oldaj;b[base]=-oldaj;
  for(int jj=0;jj<n;jj++){ if(jj!=j){ int o=2*jj-j; if(o>=0&&o<n) T[jj]+= -2*oldaj*a[o]; } }
}
static int rotationPolish(){
  int bE=1<<30; signed char tmp[N],bt[N];
  for(int r=0;r<n;r++){ for(int i=0;i<n;i++) tmp[i]=a[(i+r)%n];
    int E=0; for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=tmp[i]*tmp[i+k];E+=s*s;}
    if(E<bE){bE=E;memcpy(bt,tmp,n);} }
  if(bE<bestE){memcpy(best,bt,n);bestE=bE;return 1;} return 0;
}
int main(int argc,char**argv){
  uint64_t s=argc>1?strtoull(argv[1],0,10):1; if(!s)s=1;
  double tlim=argc>2?atof(argv[2]):10.0;
  const char*outf=argc>3?argv[3]:"ts_best.txt";
  const char*seedf=argc>4?argv[4]:"";
  int ttlo=argc>5?atoi(argv[5]):10, tthi=argc>6?atoi(argv[6]):25;
  long runlen=argc>7?atol(argv[7]):3000;
  clock_t t0=clock();
  int haveseed=0;
  if(seedf[0]){FILE*f=fopen(seedf,"r");if(f){int c,i=0;while((c=fgetc(f))!=EOF&&i<n){if(c=='+')a[i++]=1;else if(c=='-')a[i++]=-1;}fclose(f);if(i==n)haveseed=1;}}
  if(!haveseed) for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1;
  setup(); int E=energy(); bestE=E; memcpy(best,a,n); savebest(outf);
  memset(tabu,0,sizeof tabu);
  long it=0;
  int *G=malloc(sizeof(int)*N);
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    long stop=it+runlen;
    while(it<stop){
      /* compute G_j */
      for(int j=0;j<n;j++){
        int base=n+j,g=0;
        for(int k=1;k<n;k++) g+=C[k]*(b[base+k]+b[base-k]);
        G[j]=g;
      }
      int bd=1<<30,bj=-1;
      for(int j=0;j<n;j++){
        int d=-4*a[j]*G[j]+4*(n-1)+8*T[j];
        if(tabu[j]<=it||E+d<bestE){ if(d<bd){bd=d;bj=j;} }
      }
      if(bj<0){bd=1<<30;for(int j=0;j<n;j++){int d=-4*a[j]*G[j]+4*(n-1)+8*T[j];if(d<bd){bd=d;bj=j;}}}
      flip2(bj); E+=bd; tabu[bj]=it+ttlo+rn(&s,tthi-ttlo+1); it++;
      if(E<bestE){ bestE=E; memcpy(best,a,n);
        if(rotationPolish()){}
        savebest(outf); fprintf(stderr,"E=%d it=%ld\n",bestE,it);
        memcpy(a,best,n); setup(); E=bestE; }
    }
    /* perturbation restart */
    int mode=rn(&s,3);
    if(mode==0){ memcpy(a,best,n); int k=1+rn(&s,6); for(int q=0;q<k;q++){int p=rn(&s,n);a[p]=-a[p];} }
    else if(mode==1){ memcpy(a,best,n); int r=rn(&s,n); signed char tmp[N]; for(int i=0;i<n;i++) tmp[i]=a[(i+r)%n]; memcpy(a,tmp,n); }
    else { for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1; }
    setup(); E=energy(); memset(tabu,0,sizeof tabu);
  }
  printf("BEST %d\n",bestE);
  return 0;
}
