#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int n;
static int L[32][32];
static int pos[32][32];
static int best_L[32][32];
static int best_cnt = -1;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()% (unsigned long long)m); }

static void setpos(int r){ for(int c=0;c<n;c++) pos[r][L[r][c]]=c; }
static int pc(int a,int b){ /* needs pos[b] */
  int cnt=0;
  for(int c=0;c<n;c++){ int cc=pos[b][L[a][c]]; if(L[a][cc]==L[b][c]) cnt++; }
  return cnt>>1;
}
static int total(){
  for(int r=0;r<n;r++) setpos(r);
  int t=0;
  for(int a=0;a<n;a++) for(int b=a+1;b<n;b++) t+=pc(a,b);
  return t;
}
static void save(const char* path,int cnt){
  FILE*f=fopen(path,"w");
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c) fprintf(f," "); fprintf(f,"%d",best_L[r][c]); } fprintf(f,"\n"); }
  fclose(f);
  fprintf(stderr,"saved %d to %s\n",cnt,path);
}
static void consider(int cnt,const char* path){
  if(cnt>best_cnt){ best_cnt=cnt; memcpy(best_L,L,sizeof(L)); save(path,cnt); }
}
/* group table of D20 as init */
static void init_d20(){
  /* element index = i*2+j , i in 0..9, j in 0..1 ; (i1,j1)*(i2,j2)=(i1 + (j1? -i2: i2) mod10, j1^j2) */
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){
    int i1=a/2,j1=a%2,i2=b/2,j2=b%2;
    int i3=((i1 + (j1? (10-i2)%10 : i2))%10+10)%10;
    int j3=j1^j2;
    L[a][b]=i3*2+j3;
  }
}
static void init_z2z2z5(){
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){
    int x=(a/4 + b/4)%5; int u=(a%4)^(b%4);
    L[a][b]=x*4+u;
  }
}
/* random latin square via cyclic */
static void init_cyclic(){
  int rp[32],cp[32],sp[32];
  for(int i=0;i<n;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
  for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
  for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
  for(int i=n-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
  for(int a=0;a<n;a++)for(int b=0;b<n;b++) L[rp[a]][cp[b]]=sp[(a+b)%n];
}

/* random latin square of order k on symbol set sym[]: writes into sub-rows R, sub-cols C */
static void gen_trade(int k,int R[],int C[],int sym[]){
  int rp[8],cp[8],sp[8];
  for(int i=0;i<k;i++){rp[i]=i;cp[i]=i;sp[i]=i;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=rp[i];rp[i]=rp[j];rp[j]=t;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=cp[i];cp[i]=cp[j];cp[j]=t;}
  for(int i=k-1;i>0;i--){int j=rnd(i+1);int t=sp[i];sp[i]=sp[j];sp[j]=t;}
  int base[8][8];
  int mode=rnd(2);
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){
    int v;
    if(mode==0) v=(i+j)%k;
    else { /* Z2^2 style for k=4, else cyclic */
      if(k==4) v=((i&1)<<1)^(((i>>1)+(j>>1))&1)^(j&1); /* xor latin square */
      else v=(i+j)%k;
    }
    base[i][j]=v;
  }
  for(int i=0;i<k;i++)for(int j=0;j<k;j++){
    L[R[rp[i]]][C[cp[j]]] = sym[sp[base[i][j]]];
  }
}

int main(int argc,char**argv){
  n=atoi(argv[1]);
  int seed=atoi(argv[2]);
  const char* path=argv[3];
  double total_iters=atof(argv[4]);
  int initmode=atoi(argv[5]);
  rs = 0x9E3779B97F4A7C15ULL*(unsigned long long)(seed+1)+12345;
  for(int i=0;i<50;i++) xr();
  if(initmode==0) init_d20();
  else if(initmode==1) init_z2z2z5();
  else init_cyclic();
  int cur=total();
  consider(cur,path);
  fprintf(stderr,"init count %d\n",cur);
  double T=2.0;
  double Tmin=0.05;
  long long iters=(long long)total_iters;
  double cool=pow(Tmin/T, 1.0/(double)(iters/8+1));
  int R[8],C[8],sym[32];
  for(long long it=0; it<iters; it++){
    if((it & 0xfffff)==0){ T*=pow(Tmin/T, 1.0/ (double)(iters/8+1)); }
    if(T<0.05) T=0.05;
    int mt=rnd(100);
    int delta=0;
    if(mt<45){
      /* swap two rows on random subset of columns */
      int a=rnd(n), b=rnd(n); while(b==a) b=rnd(n);
      int oldsum=0;
      for(int x=0;x<n;x++) if(x!=a&&x!=b){
        oldsum += (x<a)? pc(x,a) : pc(a,x);
        oldsum += (x<b)? pc(x,b) : pc(b,x);
      }
      oldsum += pc(a,b);
      unsigned long long mask=0;
      /* random subset */
      int p=rnd(3); /* 0: half,1: small,2: complement-ish */
      for(int c=0;c<n;c++){
        int take;
        if(p==0) take=rnd(2);
        else if(p==1) take=(rnd(4)==0);
        else take=(rnd(4)!=0);
        if(take){ mask|=1ULL<<c; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
      }
      if(mask==0){ continue; }
      setpos(a); setpos(b);
      int newsum=0;
      for(int x=0;x<n;x++) if(x!=a&&x!=b){
        newsum += (x<a)? pc(x,a) : pc(a,x);
        newsum += (x<b)? pc(x,b) : pc(b,x);
      }
      newsum += pc(a,b);
      delta=newsum-oldsum;
      if(delta>=0 || (double)rnd(1000000)/1000000.0 < exp((double)delta/T)){
        cur+=delta;
      } else {
        for(int c=0;c<n;c++) if(mask>>c&1){ int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
        setpos(a); setpos(b);
      }
    } else if(mt<85){
      /* swap two columns on random subset of rows : transpose-like move */
      int a=rnd(n), b=rnd(n); while(b==a) b=rnd(n);
      /* work on transpose implicitly: just do it directly with row-symbol positions */
      /* swap L[r][a] and L[r][b] for r in subset; delta via full recompute of pairs involving changed rows */
      int oldsum=0;
      /* we need pairs among changed rows only: collect changed rows after choosing */
      /* choose subset first */
      unsigned long long mask=0;
      int p=rnd(3);
      for(int r=0;r<n;r++){
        int take;
        if(p==0) take=rnd(2);
        else if(p==1) take=(rnd(4)==0);
        else take=(rnd(4)!=0);
        if(take){ mask|=1ULL<<r; int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
      }
      if(mask==0) continue;
      /* recompute: pairs where both rows unchanged are unaffected? No: pc(a,b) uses L[a][*],L[b][*] and pos[b].
         Any pair (x,y) with both x,y unchanged: their rows unchanged and pos unchanged -> same. So only pairs with at least one changed row. */
      /* compute old sum: we must undo to compute old... instead compute new sum and old sum by undoing */
      for(int r=0;r<n;r++) if(mask>>r&1) setpos(r);
      int newsum=0;
      for(int x=0;x<n;x++) if(mask>>x&1){
        for(int y=0;y<n;y++) if(y!=x && (!(mask>>y&1) || y>x)) newsum += (y<x)? pc(y,x):pc(x,y);
      }
      /* undo to get old */
      for(int r=0;r<n;r++) if(mask>>r&1){ int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
      for(int r=0;r<n;r++) if(mask>>r&1) setpos(r);
      int oldsum2=0;
      for(int x=0;x<n;x++) if(mask>>x&1){
        for(int y=0;y<n;y++) if(y!=x && (!(mask>>y&1) || y>x)) oldsum2 += (y<x)? pc(y,x):pc(x,y);
      }
      /* redo */
      for(int r=0;r<n;r++) if(mask>>r&1){ int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
      for(int r=0;r<n;r++) if(mask>>r&1) setpos(r);
      delta=newsum-oldsum2;
      if(delta>=0 || (double)rnd(1000000)/1000000.0 < exp((double)delta/T)){
        cur+=delta;
      } else {
        for(int r=0;r<n;r++) if(mask>>r&1){ int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
        for(int r=0;r<n;r++) if(mask>>r&1) setpos(r);
      }
      (void)oldsum;
    } else {
      /* k x k latin trade */
      int k = (rnd(2)==0)?3:4;
      if(n<6) k=3;
      int used[32]; for(int i=0;i<n;i++) used[i]=0;
      for(int i=0;i<k;i++){ int r; do{ r=rnd(n);}while(used[r]); used[r]=1; R[i]=r; }
      for(int i=0;i<n;i++) used[i]=0;
      for(int i=0;i<k;i++){ int c; do{ c=rnd(n);}while(used[c]); used[c]=1; C[i]=c; }
      /* check latin */
      int ok=1;
      int sy[32]; for(int i=0;i<n;i++) sy[i]=0;
      for(int i=0;i<k&&ok;i++){ int seen[32]; for(int j=0;j<n;j++) seen[j]=0;
        for(int j=0;j<k;j++){ int s=L[R[i]][C[j]]; if(seen[s]){ok=0;break;} seen[s]=1; sy[s]=1; } }
      for(int j=0;j<k&&ok;j++){ int seen[32]; for(int i=0;i<n;i++) seen[i]=0;
        for(int i=0;i<k;i++){ int s=L[R[i]][C[j]]; if(seen[s]){ok=0;break;} seen[s]=1; } }
      if(!ok) continue;
      int cnt=0; for(int i=0;i<n;i++) if(sy[i]) cnt++;
      if(cnt!=k) continue;
      int sym2[8]; int m=0; for(int i=0;i<n;i++) if(sy[i]) sym2[m++]=i;
      int oldL[8][8];
      for(int i=0;i<k;i++)for(int j=0;j<k;j++) oldL[i][j]=L[R[i]][C[j]];
      /* old sum: pairs with at least one row in R */
      int oldsum=0;
      for(int x=0;x<n;x++){ int xin=-1; for(int i=0;i<k;i++) if(R[i]==x) xin=i;
        for(int y=x+1;y<n;y++){ int yin=-1; for(int i=0;i<k;i++) if(R[i]==y) yin=i;
          if(xin>=0||yin>=0) oldsum+=pc(x,y); } }
      gen_trade(k,R,C,sym2);
      for(int i=0;i<k;i++) setpos(R[i]);
      int newsum=0;
      for(int x=0;x<n;x++){ int xin=-1; for(int i=0;i<k;i++) if(R[i]==x) xin=i;
        for(int y=x+1;y<n;y++){ int yin=-1; for(int i=0;i<k;i++) if(R[i]==y) yin=i;
          if(xin>=0||yin>=0) newsum+=pc(x,y); } }
      delta=newsum-oldsum;
      if(delta>=0 || (double)rnd(1000000)/1000000.0 < exp((double)delta/T)){
        cur+=delta;
      } else {
        for(int i=0;i<k;i++)for(int j=0;j<k;j++) L[R[i]][C[j]]=oldL[i][j];
        for(int i=0;i<k;i++) setpos(R[i]);
      }
    }
    if((it%50000)==0){ int t=total(); if(t!=cur){ printf("DRIFT it=%lld cur=%d total=%d\n",it,cur,t); cur=t; } }
    if(cur>best_cnt){ best_cnt=cur; memcpy(best_L,L,sizeof(L)); save(path,best_cnt); }
  }
  printf("best %d\n",best_cnt);
  return 0;
}
