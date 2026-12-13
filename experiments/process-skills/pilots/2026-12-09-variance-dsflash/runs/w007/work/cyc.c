#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define R 31
#define K 16
#define NT 560
static int f[R];
static int sh[K];
static int ti[NT],tj[NT],tl[NT];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline double rndd(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static int score_of(void){
  static int cnt[27];
  int total=0;
  for(int t=0;t<NT;t++){
    memset(cnt,0,sizeof(cnt));
    for(int r=0;r<R;r++){
      int code=f[(r+sh[ti[t]])%R]*9+f[(r+sh[tj[t]])%R]*3+f[(r+sh[tl[t]])%R];
      cnt[code]=1;
    }
    int d=0;for(int q=0;q<27;q++)d+=cnt[q];
    total+=d;
  }
  return total;
}
static void print_sol(const char*p){
  FILE*o=fopen(p,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++){if(c)fputc(' ',o);fputc('0'+f[(r+sh[c])%R],o);}fputc('\n',o);}
  fclose(o);
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  const char*out=argc>3?argv[3]:"/work/cyc.txt";
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){ti[t]=i;tj[t]=j;tl[t]=l;t++;}
  for(int c=0;c<K;c++)sh[c]=c;
  for(int r=0;r<R;r++)f[r]=rnd(3);
  int cur=score_of(), best=cur; static int bf[R]; memcpy(bf,f,sizeof(f));
  clock_t t0=clock(); double T=2.0; long long it=0;
  while(1){
    if((it&15)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim)break;
      if(cur>best){best=cur;memcpy(bf,f,sizeof(f));} }
    it++;
    int x=rnd(R); int ov=f[x]; int nv=rnd(3); if(nv==ov)continue;
    f[x]=nv; int ns=score_of();
    if(ns>=cur || rndd()<exp((ns-cur)/T)) cur=ns; else f[x]=ov;
    if((it%2000)==0){T*=0.995; if(T<0.1)T=0.1;}
    if((it%20000)==0){memcpy(f,bf,sizeof(f)); cur=best; T=1.0;}
  }
  memcpy(f,bf,sizeof(f)); print_sol(out);
  fprintf(stderr,"best %d\n",best);
  return 0;
}
