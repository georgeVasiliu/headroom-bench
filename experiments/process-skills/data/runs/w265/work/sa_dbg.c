#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 20
int NN=20;
int L[MAXN][MAXN], LT[MAXN][MAXN];
int posr[MAXN][MAXN], posc[MAXN][MAXN];
int c2[MAXN][MAXN];
long total, best;
double endtime;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xrand()%(unsigned long long)n); }
static inline double rndd(){ return (xrand()>>11)*(1.0/9007199254740992.0); }

static inline int cnt2(int r,int s){
  int cnt=0; const int*pr=posr[r]; const int*Ls=L[s];
  for(int v=0;v<NN;v++){ int w=Ls[pr[v]]; if(w!=v && Ls[pr[w]]==v) cnt++; }
  return cnt/2;
}
long fullscore(){
  long t=0;
  for(int r=0;r<NN;r++)for(int s=r+1;s<NN;s++){ int x=cnt2(r,s); c2[r][s]=c2[s][r]=x; t+=x; }
  return t;
}
void buildpos(){
  for(int r=0;r<NN;r++)for(int v=0;v<NN;v++)posr[r][v]=-1;
  for(int c=0;c<NN;c++)for(int v=0;v<NN;v++)posc[c][v]=-1;
  for(int r=0;r<NN;r++)for(int c=0;c<NN;c++){ int v=L[r][c]; posr[r][v]=c; posc[c][v]=r; LT[c][r]=v; }
}
void dump(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<NN;r++){ for(int c=0;c<NN;c++) fprintf(f,"%d%c",L[r][c], c==NN-1?'\n':' '); }
  fclose(f);
}
int load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return 0;
  for(int r=0;r<NN;r++)for(int c=0;c<NN;c++) if(fscanf(f,"%d",&L[r][c])!=1){fclose(f);return 0;}
  fclose(f); return 1;
}
static inline int g(int T,int i,int j){ return T?LT[i][j]:L[i][j]; }
static inline int pr(int T,int i,int v){ return T?posc[i][v]:posr[i][v]; }
static inline int pc(int T,int j,int v){ return T?posr[j][v]:posc[j][v]; }
static inline void setcell(int T,int i,int j,int v){
  if(T){ LT[i][j]=v; L[j][i]=v; posc[i][v]=j; posr[j][v]=i; }
  else { L[i][j]=v; LT[j][i]=v; posr[i][v]=j; posc[j][v]=i; }
}
int chg_i[8],chg_j[8],chg_old[8],chg_new[8],nchg;
int aff[MAXN],naff;
int savedc2[MAXN][MAXN];
static void addaff(int r){ for(int i=0;i<naff;i++) if(aff[i]==r) return; aff[naff++]=r; }
static void apply_change(int T,int i,int j,int v){ chg_i[nchg]=i; chg_j[nchg]=j; chg_old[nchg]=g(T,i,j); chg_new[nchg]=v; nchg++; setcell(T,i,j,v); }

int make_move(int T){
  nchg=0;
  int typ=rnd(100);
  if(typ<40){
    int i1=rnd(NN), j1=rnd(NN); int a=g(T,i1,j1);
    int i2=rnd(NN); if(i2==i1) return 0;
    int b=g(T,i2,j1); if(b==a) return 0;
    int j2=pr(T,i1,b); if(j2<0||j2==j1) return 0;
    if(g(T,i2,j2)!=a) return 0;
    apply_change(T,i1,j1,b); apply_change(T,i1,j2,a);
    apply_change(T,i2,j1,a); apply_change(T,i2,j2,b);
  } else {
    int i1=rnd(NN), j1=rnd(NN); int a=g(T,i1,j1);
    int b=rnd(NN); if(b==a) return 0;
    int j2=pr(T,i1,b); if(j2<0) return 0;
    int i2=pc(T,j1,b); if(i2<0||i2==i1) return 0;
    int j3=pr(T,i2,a); if(j3<0||j3==j1||j3==j2) return 0;
    int i3=pc(T,j2,a); if(i3<0||i3==i1||i3==i2) return 0;
    if(g(T,i3,j3)!=b) return 0;
    apply_change(T,i1,j1,b); apply_change(T,i1,j2,a);
    apply_change(T,i2,j1,a); apply_change(T,i2,j3,b);
    apply_change(T,i3,j2,b); apply_change(T,i3,j3,a);
  }
  return 1;
}
void undo(int T){ for(int k=nchg-1;k>=0;k--) setcell(T,chg_i[k],chg_j[k],chg_old[k]); }
void compute_aff(int T){ naff=0; for(int k=0;k<nchg;k++) addaff(T?chg_j[k]:chg_i[k]); }
void update_score(){
  for(int q=0;q<naff;q++){ int r=aff[q]; for(int s=0;s<NN;s++) if(s!=r){ int x=cnt2(r,s); c2[r][s]=c2[s][r]=x; } }
  long t=0; for(int r=0;r<NN;r++)for(int s=r+1;s<NN;s++) t+=c2[r][s];
  total=t;
}

int main(int argc,char**argv){
  const char*seedfile=argc>1?argv[1]:"rand";
  double budget=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"best.txt";
  double T0=argc>4?atof(argv[4]):1.5;
  double T1=argc>5?atof(argv[5]):0.15;
  if(argc>6) rngstate=strtoull(argv[6],0,10)|1;
  if(strcmp(seedfile,"rand")==0){
    for(int r=0;r<NN;r++)for(int c=0;c<NN;c++)L[r][c]=(r+c)%NN;
    for(int r=0;r<NN;r++)for(int c=NN-1;c>0;c--){int k=rnd(c+1); int t=L[r][c];L[r][c]=L[r][k];L[r][k]=t;}
  } else if(!load(seedfile)){ printf("cannot load\n"); return 1; }
  buildpos();
  total=fullscore(); best=total; dump(out);
  fprintf(stderr,"start score=%ld\n",total);
  endtime=(double)clock()/CLOCKS_PER_SEC+budget;
  long iters=0, acc=0, nmf=0; long sumd=0; long nsucc=0;
  double T=T0; double tstart=(double)clock()/CLOCKS_PER_SEC;
  while(1){
    if((iters&255)==0){
      double el=(double)clock()/CLOCKS_PER_SEC;
      if(el>endtime) break;
      double frac=(el-tstart)/budget; if(frac>1)frac=1;
      T=T0*pow(T1/T0,frac);
    }
    iters++;
    int Tr=rnd(2);
    if(!make_move(Tr)){ nmf++; continue; }
    long old=total;
    compute_aff(Tr);
    for(int q=0;q<naff;q++) memcpy(savedc2[aff[q]],c2[aff[q]],NN*sizeof(int));
    update_score();
    long d=total-old; sumd+=d; nsucc++;
    if(d>=0 || rndd()<exp((double)d/T)){
      acc++;
      if(total>best){ best=total; dump(out); }
    } else {
      undo(Tr);
      for(int q=0;q<naff;q++) memcpy(c2[aff[q]],savedc2[aff[q]],NN*sizeof(int));
      total=old;
    }
  }
  fprintf(stderr,"iters=%ld acc=%ld nmf=%ld nsucc=%ld sumd=%ld best=%ld final=%ld\n",iters,acc,nmf,nsucc,sumd,best,total);
  printf("BEST %ld\n",best);
  return 0;
}
