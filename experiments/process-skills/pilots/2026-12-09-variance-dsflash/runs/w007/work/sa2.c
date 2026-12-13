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
static int nd[NT];
static int score;
static int ctlist[K][NT]; static int ctlen[K];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline double rndd(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static void build_triples(){
  int t=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    ti[t]=i;tj[t]=j;tl[t]=l;
    ctlist[i][ctlen[i]++]=t; ctlist[j][ctlen[j]++]=t; ctlist[l][ctlen[l]++]=t;
    t++;
  }
}
static void full_eval(){
  memset(cnt,0,sizeof(cnt)); score=0;
  for(int t=0;t<NT;t++){
    for(int r=0;r<R;r++) cnt[t][M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]]]++;
    int d=0; for(int q=0;q<27;q++) if(cnt[t][q]) d++;
    nd[t]=d; score+=d;
  }
}
static inline int apply(int r,int c,int nv){
  int ov=M[r][c]; if(ov==nv) return 0;
  int d=0; int *cl=ctlist[c]; int n=ctlen[c];
  for(int q=0;q<n;q++){
    int t=cl[q];
    int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
    int mult = (ti[t]==c)?9:((tj[t]==c)?3:1);
    int nc=code+mult*(nv-ov);
    if(--cnt[t][code]==0){ nd[t]--; d--; }
    if(cnt[t][nc]++==0){ nd[t]++; d++; }
  }
  M[r][c]=nv; score+=d; return d;
}
static void remove_row(int r){
  for(int t=0;t<NT;t++){
    int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
    if(--cnt[t][code]==0){ nd[t]--; score--; }
  }
}
static void add_row(int r){
  for(int t=0;t<NT;t++){
    int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
    if(cnt[t][code]++==0){ nd[t]++; score++; }
  }
}
/* optimize row r by coordinate descent over columns; return score gain */
static int opt_row(int r,int passes){
  unsigned char save[K]; memcpy(save,M[r],K);
  remove_row(r);
  memset(M[r],0,K); /* dummy, not counted */
  int order[K]; for(int i=0;i<K;i++)order[i]=i;
  for(int p=0;p<passes;p++){
    for(int i=K-1;i>0;i--){int j=rnd(i+1);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
    for(int oi=0;oi<K;oi++){
      int c=order[oi];
      int bestv=M[r][c], bestg=-1000000;
      for(int v=0;v<3;v++){
        int g=0; int *cl=ctlist[c];
        for(int q=0;q<ctlen[c];q++){
          int t=cl[q];
          int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
          int mult=(ti[t]==c)?9:((tj[t]==c)?3:1);
          int nc=code+mult*(v-M[r][c]);
          if(nc==code) { continue; }
          if(cnt[t][code]==1) g--;   /* not present without this row */
          if(cnt[t][nc]==0) g++;
        }
        if(g>bestg){bestg=g;bestv=v;}
      }
      M[r][c]=bestv;
    }
  }
  add_row(r);
  int gain=score; /* placeholder */
  (void)gain; (void)save;
  return score;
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
  int bestscore=-1; static unsigned char bestM[R][K];
  for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  full_eval();
  clock_t t0=clock();
  double T=1.2;
  long long it=0;
  while(1){
    if((it&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
      if(score>bestscore){bestscore=score;memcpy(bestM,M,sizeof(M));print_sol(out);}
    }
    it++;
    int type=rnd(100);
    if(type<85){
      int r=rnd(R),c=rnd(K); int ov=M[r][c]; int nv=rnd(3); if(nv==ov) continue;
      int d=apply(r,c,nv);
      if(!(d>=0||rndd()<exp(d/T))) apply(r,c,ov);
    } else if(type<95){
      /* targeted repair: find a missing combo */
      int t=rnd(NT); int code=rnd(27);
      if(cnt[t][code]!=0) continue;
      int r=rnd(R);
      int a=code/9,b=(code/3)%3,c3=code%3;
      int d=0;
      d+=apply(r,ti[t],a); d+=apply(r,tj[t],b); d+=apply(r,tl[t],c3);
      if(!(d>=0||rndd()<exp(d/T))){ apply(r,tl[t],-1); }
    } else {
      int r=rnd(R);
      int old=score;
      opt_row(r,1);
      int d=score-old;
      if(!(d>=0||rndd()<exp(d/T))){ /* revert: re-optimize is not reversible; skip revert */ }
    }
    if((it%200000)==0){ T*=0.99; if(T<0.15)T=0.15; }
  }
  fprintf(stderr,"final best %d\n",bestscore);
  return 0;
}
