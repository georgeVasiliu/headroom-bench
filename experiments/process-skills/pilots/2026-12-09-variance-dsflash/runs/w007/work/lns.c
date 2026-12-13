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
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345;
  const char*out=argc>3?argv[3]:"/work/lns.txt";
  const char*in=argc>4?argv[4]:0;
  build_triples();
  if(!(in&&load_sol(in))) for(int r=0;r<R;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  full_eval();
  int best=score; static unsigned char bestM[R][K]; memcpy(bestM,M,sizeof(M)); print_sol(out);
  clock_t t0=clock();
  long long it=0; double T=1.0;
  unsigned char save[6][K];
  while(1){
    if((it&63)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim)break;
      if(score>best){best=score;memcpy(bestM,M,sizeof(M));print_sol(out);} }
    it++;
    int type=rnd(100);
    if(type<50){
      int r=rnd(R),c=rnd(K); int ov=M[r][c]; int nv=rnd(3); if(nv==ov)continue;
      int d=apply(r,c,nv);
      if(!(d>=0||rndd()<exp(d/T))) apply(r,c,ov);
    } else {
      int nb=1+rnd(4);
      int rows[6]; int used[R]={0};
      for(int i=0;i<nb;i++){int r;do{r=rnd(R);}while(used[r]);used[r]=1;rows[i]=r;memcpy(save[i],M[r],K);}
      int base=score;
      double Tb=0.6+0.8*rndd();
      int moves=200+800*rnd(100)/100;
      for(int m=0;m<moves;m++){
        int i=rnd(nb); int r=rows[i]; int c=rnd(K); int ov=M[r][c]; int nv=rnd(3); if(nv==ov)continue;
        int d=apply(r,c,nv);
        if(!(d>=0||rndd()<exp(d/Tb))) apply(r,c,ov);
      }
      int d=score-base;
      if(!(d>0 || (d==0&&rnd(2)) || rndd()<exp(d/Tb))){
        for(int i=0;i<nb;i++)for(int c=0;c<K;c++) apply(rows[i],c,save[i][c]);
      }
    }
    if((it%5000)==0){T*=0.999; if(T<0.2)T=0.2;}
  }
  if(score>best){best=score;memcpy(bestM,M,sizeof(M));print_sol(out);}
  fprintf(stderr,"best %d\n",best);
  return 0;
}
