#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define R 31
#define K 16
#define NT 560
static unsigned char M[R][K];
static int ti[NT],tj[NT],tl[NT];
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
    ctlist[i][ctlen[i]++]=t; ctlist[j][ctlen[j]++]=t; ctlist[l][ctlen[l]++]=t; t++;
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
    int mult=(ti[t]==c)?9:((tj[t]==c)?3:1);
    int nc=code+mult*(nv-ov);
    if(--cnt[t][code]==0){ nd[t]--; d--; }
    if(cnt[t][nc]++==0){ nd[t]++; d++; }
  }
  M[r][c]=nv; score+=d; return d;
}
static void print_sol(const char*p){
  FILE*o=fopen(p,"w");
  for(int r=0;r<R;r++){for(int c=0;c<K;c++){if(c)fputc(' ',o);fputc('0'+M[r][c],o);}fputc('\n',o);}
  fclose(o);
}
static int load_sol(const char*p){
  FILE*o=fopen(p,"r"); if(!o) return 0;
  for(int r=0;r<R;r++)for(int c=0;c<K;c++){int v;if(fscanf(o,"%d",&v)!=1){fclose(o);return 0;}M[r][c]=v;}
  fclose(o); return 1;
}
static int opt_col(int c,int moves,double T0){
  int base=score; double T=T0;
  for(int m=0;m<moves;m++){
    int r=rnd(R); int ov=M[r][c]; int nv=rnd(3); if(nv==ov) continue;
    int d=apply(r,c,nv);
    if(!(d>=0||rndd()<exp(d/T))) apply(r,c,ov);
    if((m&255)==255) T*=0.99;
  }
  return score-base;
}
static void remove_row(int r){ for(int t=0;t<NT;t++){ int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]]; if(--cnt[t][code]==0){nd[t]--;score--;} } }
static void add_row(int r){ for(int t=0;t<NT;t++){ int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]]; if(cnt[t][code]++==0){nd[t]++;score++;} } }
static int opt_row(int r,int passes){
  unsigned char old[K]; memcpy(old,M[r],K); int oldscore=score;
  remove_row(r);
  int order[K]; for(int i=0;i<K;i++)order[i]=i;
  for(int p=0;p<passes;p++){
    for(int i=K-1;i>0;i--){int j=rnd(i+1);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
    for(int oi=0;oi<K;oi++){
      int c=order[oi]; int bestv=M[r][c], bestg=-1000000;
      for(int v=0;v<3;v++){ if(v==M[r][c]) continue;
        int g=0; int *cl=ctlist[c];
        for(int q=0;q<ctlen[c];q++){ int t=cl[q];
          int code=M[r][ti[t]]*9+M[r][tj[t]]*3+M[r][tl[t]];
          int mult=(ti[t]==c)?9:((tj[t]==c)?3:1);
          int nc=code+mult*(v-M[r][c]);
          if(cnt[t][code]==1) g--; if(cnt[t][nc]==0) g++; }
        if(g>bestg){bestg=g;bestv=v;}
      }
      if(bestv!=M[r][c]) M[r][c]=bestv;
    }
  }
  add_row(r);
  return score-oldscore;
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  const char*out=argc>3?argv[3]:"/work/mix.txt";
  const char*in=argc>4?argv[4]:0;
  build_triples();
  if(!(in&&load_sol(in))) for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  full_eval();
  int best=score; static unsigned char bestM[R][K]; memcpy(bestM,M,sizeof(M)); print_sol(out);
  clock_t t0=clock(); long long sweep=0; int stuck=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim)break;
    sweep++;
    int order[K]; for(int i=0;i<K;i++)order[i]=i;
    for(int i=K-1;i>0;i--){int j=rnd(i+1);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
    for(int oi=0;oi<K;oi++) opt_col(order[oi],2500,1.0);
    /* row passes */
    for(int i=0;i<8;i++){ int r=rnd(R); unsigned char old[K]; memcpy(old,M[r],K); int d=opt_row(r,2);
      if(d<0){ remove_row(r); memcpy(M[r],old,K); add_row(r);} }
    /* cell SA */
    for(int m=0;m<20000;m++){ int r=rnd(R),c=rnd(K); int ov=M[r][c]; int nv=rnd(3); if(nv==ov)continue;
      int d=apply(r,c,nv); if(!(d>=0||rndd()<exp(d/0.5))) apply(r,c,ov); }
    if(score>best){best=score;memcpy(bestM,M,sizeof(M));print_sol(out);stuck=0;
      fprintf(stderr,"sweep %lld best %d t=%.1f\n",sweep,best,el);}
    else {stuck++; if(stuck>3){ memcpy(M,bestM,sizeof(M)); full_eval();
        int c=rnd(K); for(int r=0;r<R;r++) M[r][c]=rnd(3); full_eval(); stuck=0;} }
  }
  fprintf(stderr,"final best %d\n",best);
  return 0;
}
