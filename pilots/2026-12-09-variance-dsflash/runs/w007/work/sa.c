#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define R 31
#define K 16
#define NT 560
static unsigned char M[R][K];
static int ti[NT], tj[NT], tl[NT];
static int cnt[NT][27];
static int distinct_[NT];
static int score;
static int ctlist[K][NT]; static int ctlen[K];
static int mul_for[NT][3]; /* multiplier when moving col ti,tj,tl */

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline double rndd(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static void build_triples(){
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    ti[t]=i;tj[t]=j;tl[t]=l;
    ctlist[i][ctlen[i]++]=t;
    ctlist[j][ctlen[j]++]=t;
    ctlist[l][ctlen[l]++]=t;
    t++;
  }
}
static void full_eval(){
  memset(cnt,0,sizeof(cnt));
  score=0;
  for(int t=0;t<NT;t++){
    for(int r=0;r<R;r++){
      int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
      cnt[t][code]++;
    }
    int d=0; for(int q=0;q<27;q++) if(cnt[t][q]) d++;
    distinct_[t]=d; score+=d;
  }
}
/* returns delta, applies move */
static inline int apply(int r,int c,int nv){
  int ov=M[r][c];
  int d=0;
  int *cl=ctlist[c]; int n=ctlen[c];
  for(int q=0;q<n;q++){
    int t=cl[q];
    int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
    int mult;
    if(ti[t]==c) mult=9; else if(tj[t]==c) mult=3; else mult=1;
    int nc=code+mult*(nv-ov);
    if(--cnt[t][code]==0){ distinct_[t]--; d--; }
    if(cnt[t][nc]++==0){ distinct_[t]++; d++; }
  }
  M[r][c]=nv;
  score+=d;
  return d;
}
static void print_sol(const char*p){
  FILE*f=fopen(p,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++){if(c)fputc(' ',f);fputc('0'+M[r][c],f);}fputc('\n',f);}
  fclose(f);
}
int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL+12345;
  const char*out = argc>3?argv[3]:"/work/best.txt";
  build_triples();
  int bestscore=-1;
  static unsigned char bestM[R][K];
  /* init random */
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  full_eval();
  clock_t t0=clock();
  double T=1.6, Tmin=0.06;
  long long it=0;
  while(1){
    if((it&1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
      if(score>bestscore){bestscore=score;memcpy(bestM,M,sizeof(M));print_sol(out);
        fprintf(stderr,"best %d at t=%.1f\n",bestscore,el);}
    }
    it++;
    int r=rnd(R), c=rnd(K);
    int ov=M[r][c];
    int nv=rnd(3);
    if(nv==ov) continue;
    int d=apply(r,c,nv);
    int keep = (d>=0) || (rndd()<exp(d/T));
    if(!keep) apply(r,c,ov);
    if((it%50000)==0){ T*=0.995; if(T<Tmin) T=Tmin; }
    /* occasional reheat / restore best */
    if((it%4000000)==0){ memcpy(M,bestM,sizeof(M)); full_eval(); T=0.8; }
  }
  fprintf(stderr,"final best %d\n",bestscore);
  return 0;
}
