#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int n;
static int L[24][24];
static int colof[24][24];
static int bestL[24][24];
static int cur,best;

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int k){ return (int)(rnd()%(unsigned long long)k); }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static inline int pairk(int r1,int r2){
  int pi[24];
  for(int c=0;c<n;c++) pi[c]=colof[r2][L[r1][c]];
  int cnt=0;
  for(int c=0;c<n;c++){ int d=pi[c]; if(d>c && pi[d]==c) cnt++; }
  return cnt;
}
static int fullscore(){
  int s=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) s+=pairk(i,j);
  return s;
}
static void setpos(int r,int c,int s){ L[r][c]=s; colof[r][s]=c; }
static void rebuild(){ for(int r=0;r<n;r++)for(int c=0;c<n;c++) colof[r][L[r][c]]=c; }

static int pi_[24];

int main(int argc,char**argv){
  n=atoi(argv[1]); rs=strtoull(argv[2],0,10); double secs=atof(argv[3]);
  const char*out=argv[4];
  double T0=atof(argv[5]), T1=atof(argv[6]);
  int mode=atoi(argv[7]); const char*initf=argc>8?argv[8]:"";
  clock_t t0=clock();
  if(mode==0){ for(int r=0;r<n;r++)for(int c=0;c<n;c++) setpos(r,c,(r+c)%n); }
  else if(mode==2){ // dihedral table if n even
    int h=n/2;
    for(int r=0;r<n;r++)for(int c=0;c<n;c++){
      int ur=r%h, ir=r/h, uc=c%h, ic=c/h;
      int u=(ur + ((ir==0)?uc:((h-uc)%h)))%h;
      int i=ir^ic;
      setpos(r,c,u+h*i);
    }
  } else if(mode==3){ // random: start cyclic then random cycle switches
    for(int r=0;r<n;r++)for(int c=0;c<n;c++) setpos(r,c,(r+c)%n);
    for(int it=0;it<200*n;it++){
      int r1=rndi(n),r2=rndi(n); if(r1==r2)continue;
      int pi[24]; for(int c=0;c<n;c++) pi[c]=colof[r2][L[r1][c]];
      int st=rndi(n); int x=st; do{ int y=L[r1][x]; setpos(r1,x,L[r2][x]); setpos(r2,x,y); x=pi[x]; }while(x!=st);
    }
  } else { // read file
    FILE*f=fopen(initf,"r"); for(int r=0;r<n;r++)for(int c=0;c<n;c++){ int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"bad\n");exit(1);} setpos(r,c,v);} fclose(f);
  }
  rebuild();
  cur=fullscore(); best=cur; memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"init score %d\n",cur);
  long long K=200000;
  double Tcur=T0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    for(long long m=0;m<K;m++){
      double frac=(double)m/K;
      Tcur=T1*pow(T0/T1,frac);
      int r1=rndi(n), r2=rndi(n);
      if(r1==r2) continue;
      for(int c=0;c<n;c++) pi_[c]=colof[r2][L[r1][c]];
      int start=rndi(n);
      int cyc[24]; int cl=0; int x=start;
      do { cyc[cl++]=x; x=pi_[x]; } while(x!=start && cl<24);
      int old1[24],old2[24];
      for(int i=0;i<cl;i++){ old1[i]=L[r1][cyc[i]]; old2[i]=L[r2][cyc[i]]; }
      int d=0;
      for(int r=0;r<n;r++){
        if(r==r1||r==r2) continue;
        d-=pairk(r1,r); d-=pairk(r2,r);
      }
      for(int i=0;i<cl;i++){ setpos(r1,cyc[i],old2[i]); setpos(r2,cyc[i],old1[i]); }
      for(int r=0;r<n;r++){
        if(r==r1||r==r2) continue;
        d+=pairk(r1,r); d+=pairk(r2,r);
      }
      if(d>=0 || rndd()<exp((double)d/Tcur)){
        cur+=d;
        if(cur>best){ best=cur; memcpy(bestL,L,sizeof(L)); }
      } else {
        for(int i=0;i<cl;i++){ setpos(r1,cyc[i],old1[i]); setpos(r2,cyc[i],old2[i]); }
      }
    }
  }
  printf("n=%d best=%d\n",n,best);
  FILE*f=fopen(out,"w");
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c) fprintf(f," "); fprintf(f,"%d",bestL[r][c]); } fprintf(f,"\n"); }
  fclose(f);
  return 0;
}
