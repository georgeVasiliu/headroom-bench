#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 20

static int L[N][N];
static int K[N][N];
static long total;
static unsigned long long rs;

static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static int pc(int r1,int r2){
  int d[N]; int cnt=0; int x,y;
  for(int c=0;c<N;c++) d[L[r1][c]]=L[r2][c];
  for(x=0;x<N;x++){ y=d[x]; if(y!=x && d[y]==x) cnt++; }
  return cnt>>1;
}

static long fullscore(void){ long t=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) t+=pc(i,j); return t; }
static void recomputeK(void){ for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) K[i][j]=K[j][i]=pc(i,j); }

static void writeout(const char*path){
  FILE*f=fopen(path,"w");
  if(!f) return;
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",L[i][j]); } fputc('\n',f);} 
  fclose(f);
}

static void init_d10(void){
  /* element (i,eps) -> index 2*i+eps ; (i,e)*(k,l) = (i + (-1)^e k mod 10, e+l) */
  for(int i=0;i<10;i++) for(int e=0;e<2;e++)
    for(int k=0;k<10;k++) for(int l=0;l<2;l++){
      int s = e? -1 : 1;
      int ii = ((i + s*k)%10+10)%10;
      int ee = e^l;
      L[2*i+e][2*k+l] = 2*ii+ee;
    }
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: sa seed iters T0 T1 out [infile]\n"); return 1; }
  unsigned long long seed = strtoull(argv[1],0,10);
  long iters = atol(argv[2]);
  double T0=atof(argv[3]), T1=atof(argv[4]);
  const char*out=argv[5];
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd64();

  if(argc>=7){
    FILE*f=fopen(argv[6],"r");
    if(!f){ fprintf(stderr,"cannot open %s\n",argv[6]); return 1; }
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){ fprintf(stderr,"read err\n"); return 1; }
    fclose(f);
  } else init_d10();

  recomputeK();
  total = fullscore();
  int BEST[N][N]; memcpy(BEST,L,sizeof L); long bestscore=total;
  long start=total;
  writeout(out);

  double cool = pow(T1/T0, 1.0/(double)(iters>0?iters:1));
  double T=T0;
  for(long it=0; it<iters; ++it){
    T *= cool;
    if((it%10000)==0) fprintf(stderr,"it %ld T %.3f total %ld best %ld\n",it,T,total,bestscore);
    int type = rndi(100);
    if(type<50){
      int r1=rndi(N), r2=rndi(N); if(r1==r2) continue;
      int pos[N]; for(int c=0;c<N;c++) pos[L[r2][c]]=c;
      int phi[N]; for(int c=0;c<N;c++) phi[c]=pos[L[r1][c]];
      int vis[N]; memset(vis,0,sizeof vis);
      int cyc[10][N], cl[10], ncy=0;
      for(int c=0;c<N;c++) if(!vis[c]){ int x=c; cl[ncy]=0; while(!vis[x]){ vis[x]=1; cyc[ncy][cl[ncy]++]=x; x=phi[x]; } ncy++; }
      int use[N]; memset(use,0,sizeof use); int any=0;
      if(rndd()<0.7){
        int cnt=0; for(int i=0;i<ncy;i++) if(cl[i]>=3) cnt++;
        if(cnt==0) continue;
        int pick=rndi(cnt);
        for(int i=0;i<ncy;i++) if(cl[i]>=3){ if(pick==0){ for(int t=0;t<cl[i];t++) use[cyc[i][t]]=1; break;} pick--; }
      } else {
        for(int i=0;i<ncy;i++) if(cl[i]>=3 && rndd()<0.5){ for(int t=0;t<cl[i];t++) use[cyc[i][t]]=1; any=1; }
        if(!any) continue;
      }
      long old=0; int ok1[N],ok2[N];
      for(int s=0;s<N;s++) if(s!=r1){ ok1[s]=K[r1][s]; old+=K[r1][s]; }
      for(int s=0;s<N;s++) if(s!=r2){ ok2[s]=K[r2][s]; old+=K[r2][s]; }
      for(int c=0;c<N;c++) if(use[c]){ int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
      long nw=0; int nk1[N],nk2[N];
      for(int s=0;s<N;s++) if(s!=r1){ nk1[s]=pc(r1,s); nw+=nk1[s]; }
      for(int s=0;s<N;s++) if(s!=r2){ nk2[s]=pc(r2,s); nw+=nk2[s]; }
      long delta=nw-old;
      if(delta>=0 || rndd()<exp((double)delta/T)){
        total+=delta;
        for(int s=0;s<N;s++) if(s!=r1) K[r1][s]=K[s][r1]=nk1[s];
        for(int s=0;s<N;s++) if(s!=r2) K[r2][s]=K[s][r2]=nk2[s];
      } else {
        for(int c=0;c<N;c++) if(use[c]){ int tmp=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=tmp; }
      }
    } else if(type<75){
      /* symbol cycle */
      int a=rndi(N), b=rndi(N); if(a==b) continue;
      int ra[N], rb[N];
      for(int c=0;c<N;c++){ ra[c]=-1; rb[c]=-1; for(int r=0;r<N;r++){ int v=L[r][c]; if(v==a) ra[c]=r; else if(v==b) rb[c]=r; } }
      int psi[N];
      for(int c=0;c<N;c++){ int row=ra[c]; psi[c]=-1; for(int cc=0;cc<N;cc++) if(L[row][cc]==b){ psi[c]=cc; break; } }
      int vis[N]; memset(vis,0,sizeof vis);
      int cyc[10][N], cl[10], ncy=0;
      for(int c=0;c<N;c++) if(!vis[c]){ int x=c; cl[ncy]=0; while(!vis[x]){ vis[x]=1; cyc[ncy][cl[ncy]++]=x; x=psi[x]; } ncy++; }
      int use[N]; memset(use,0,sizeof use); int any=0;
      if(rndd()<0.7){
        int cnt=0; for(int i=0;i<ncy;i++) if(cl[i]>=3) cnt++;
        if(cnt==0) continue;
        int pick=rndi(cnt);
        for(int i=0;i<ncy;i++) if(cl[i]>=3){ if(pick==0){ for(int t=0;t<cl[i];t++) use[cyc[i][t]]=1; break;} pick--; }
      } else {
        for(int i=0;i<ncy;i++) if(cl[i]>=3 && rndd()<0.5){ for(int t=0;t<cl[i];t++) use[cyc[i][t]]=1; any=1; }
        if(!any) continue;
      }
      int touched[N]; memset(touched,0,sizeof touched);
      for(int c=0;c<N;c++) if(use[c]){ touched[ra[c]]=1; touched[rb[c]]=1; }
      long old=0;
      for(int r=0;r<N;r++) if(touched[r]) for(int s=0;s<N;s++) if(s!=r) old+=K[r][s];
      for(int c=0;c<N;c++) if(use[c]){ L[ra[c]][c]=b; L[rb[c]][c]=a; }
      long nw=0; int nk[N][N];
      for(int r=0;r<N;r++) if(touched[r]) for(int s=0;s<N;s++) if(s!=r){ int v=pc(r,s); nk[r][s]=v; nw+=v; }
      long delta=nw-old;
      if(delta>=0 || rndd()<exp((double)delta/T)){
        total+=delta;
        for(int r=0;r<N;r++) if(touched[r]) for(int s=0;s<N;s++) if(s!=r) K[r][s]=K[s][r]=nk[r][s];
      } else {
        for(int c=0;c<N;c++) if(use[c]){ L[ra[c]][c]=a; L[rb[c]][c]=b; }
      }
    } else {
      /* column cycle: swap entries between two columns along row-cycles */
      int c1=rndi(N), c2=rndi(N); if(c1==c2) continue;
      int pos[N]; for(int r=0;r<N;r++) pos[L[r][c2]]=r;
      int phi[N]; for(int r=0;r<N;r++) phi[r]=pos[L[r][c1]];
      int vis[N]; memset(vis,0,sizeof vis);
      int cyc[10][N], cl[10], ncy=0;
      for(int r=0;r<N;r++) if(!vis[r]){ int x=r; cl[ncy]=0; while(!vis[x]){ vis[x]=1; cyc[ncy][cl[ncy]++]=x; x=phi[x]; } ncy++; }
      int use[N]; memset(use,0,sizeof use); int any=0;
      if(rndd()<0.7){
        int cnt=0; for(int i=0;i<ncy;i++) if(cl[i]>=3) cnt++;
        if(cnt==0) continue;
        int pick=rndi(cnt);
        for(int i=0;i<ncy;i++) if(cl[i]>=3){ if(pick==0){ for(int t=0;t<cl[i];t++) use[cyc[i][t]]=1; break;} pick--; }
      } else {
        for(int i=0;i<ncy;i++) if(cl[i]>=3 && rndd()<0.5){ for(int t=0;t<cl[i];t++) use[cyc[i][t]]=1; any=1; }
        if(!any) continue;
      }
      long old=0;
      for(int r=0;r<N;r++) if(use[r]) for(int s=0;s<N;s++) if(s!=r) old+=K[r][s];
      for(int r=0;r<N;r++) if(use[r]){ int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
      long nw=0; int nk[N][N];
      for(int r=0;r<N;r++) if(use[r]) for(int s=0;s<N;s++) if(s!=r){ int v=pc(r,s); nk[r][s]=v; nw+=v; }
      long delta=nw-old;
      if(delta>=0 || rndd()<exp((double)delta/T)){
        total+=delta;
        for(int r=0;r<N;r++) if(use[r]) for(int s=0;s<N;s++) if(s!=r) K[r][s]=K[s][r]=nk[r][s];
      } else {
        for(int r=0;r<N;r++) if(use[r]){ int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
      }
    }
    if(total>bestscore){
      long chk=fullscore();
      if(chk!=total){ fprintf(stderr,"MISMATCH %ld vs %ld\n",chk,total); return 2; }
      bestscore=total; memcpy(BEST,L,sizeof L); writeout(out);
    }
  }
  /* restore best */
  memcpy(L,BEST,sizeof L);
  long fin=fullscore();
  fprintf(stderr,"start %ld best %ld final %ld\n",start,bestscore,fin);
  writeout(out);
  printf("%ld\n",bestscore);
  return 0;
}
