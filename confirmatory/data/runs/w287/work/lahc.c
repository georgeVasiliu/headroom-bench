#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MX 20
static int N;
static int L[MX][MX], pos[MX][MX], rowpos[MX][MX], T[MX][MX];
static int total;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }

static int paircount(int r,int s){
  int cnt=0; const int*pr=L[r]; const int*ps=pos[s];
  for(int c=0;c<N;c++){ int c2=ps[pr[c]]; if(c2>c && ps[pr[c2]]==c) cnt++; }
  return cnt;
}
static void recompute_all(void){
  total=0;
  for(int r=0;r<N;r++) for(int s=r+1;s<N;s++){ int v=paircount(r,s); T[r][s]=v; total+=v; }
}
static void rebuild_pos(void){
  for(int r=0;r<N;r++) for(int c=0;c<N;c++){ pos[r][L[r][c]]=c; rowpos[c][L[r][c]]=r; }
}
static void build(int mode){
  int m=N/2;
  if(mode==0){ /* cyclic */
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) L[r][c]=(r+c)%N;
  } else if(mode==1){ /* dihedral Z_m x| Z_2 : elements (i,e) -> i + m*e */
    for(int a=0;a<N;a++) for(int b=0;b<N;b++){
      int i=a%m, e=a/m, j=b%m, f=b/m;
      int i2=((i + ((e? (m-j)%m : j)))%m+m)%m;
      int e2=e^f;
      L[a][b]=i2 + m*e2;
    }
  } else if(mode==2 && N==20){ /* Z2^2 x Z5 */
    /* elements (a in 0..3, i in 0..4) -> a*5+i */
    for(int x=0;x<N;x++) for(int y=0;y<N;y++){
      int a=x/5,i=x%5,b=y/5,j=y%5;
      L[x][y]=((a^b))*5 + ((i+j)%5);
    }
  } else { /* cyclic + random perms of rows/cols/syms */
    int pr[MX],pc[MX],ps2[MX];
    for(int i=0;i<N;i++){pr[i]=i;pc[i]=i;ps2[i]=i;}
    for(int i=N-1;i>0;i--){int j=ri(i+1);int t=pr[i];pr[i]=pr[j];pr[j]=t;}
    for(int i=N-1;i>0;i--){int j=ri(i+1);int t=pc[i];pc[i]=pc[j];pc[j]=t;}
    for(int i=N-1;i>0;i--){int j=ri(i+1);int t=ps2[i];ps2[i]=ps2[j];ps2[j]=t;}
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) L[pr[r]][pc[c]]=ps2[(r+c)%N];
  }
}
static void write_file(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ if(c)fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f); }
  fclose(f);
}

static void swap_row_entries(int r1,int r2,int*cols,int nc){
  for(int i=0;i<nc;i++){ int c=cols[i]; int v1=L[r1][c], v2=L[r2][c];
    L[r1][c]=v2; L[r2][c]=v1;
    pos[r1][v2]=c; pos[r2][v1]=c; rowpos[c][v2]=r1; rowpos[c][v1]=r2; }
}
static void swap_col_entries(int c1,int c2,int*rows,int nr){
  for(int i=0;i<nr;i++){ int r=rows[i]; int v1=L[r][c1], v2=L[r][c2];
    L[r][c1]=v2; L[r][c2]=v1;
    pos[r][v2]=c1; pos[r][v1]=c2; rowpos[c1][v2]=r; rowpos[c2][v1]=r; }
}

int main(int argc,char**argv){
  N=atoi(argv[1]); int mode=atoi(argv[2]);
  long long iters=atoll(argv[3]);
  rs=strtoull(argv[4],0,10); if(!rs)rs=88172645463325252ULL;
  double T0=atof(argv[5]), T1=atof(argv[6]);
  const char*out=argc>7?argv[7]:"/work/best.txt"; int LH=argc>8?atoi(argv[8]):5000; static int hist[1000000]; for(int i=0;i<LH;i++)hist[i]=total;
  build(mode); rebuild_pos(); recompute_all();
  int best=total;
  printf("start mode=%d score=%d\n",mode,total); fflush(stdout);
  write_file(out);
  double mult=pow(T1/T0,1.0/(double)iters);
  double Temp=T0;
  int ai[MX*MX], bi[MX*MX], oldv[MX*MX], newv[MX*MX];
  int cols[MX], vis[MX], cycOf[MX], cycList[MX][MX], lens[MX];
  for(long long it=0; it<iters; it++){
    Temp*=mult;
    int A[MX], na=0;
    int moveType = ri(2); /* 0 row, 1 col */
    int doCols=-1; int nc=0;
    if(moveType==0){
      int r1=ri(N), r2=ri(N); if(r1==r2){continue;}
      int sig[MX];
      for(int c=0;c<N;c++) sig[c]=pos[r2][L[r1][c]];
      int ncy=0; for(int c=0;c<N;c++) vis[c]=0;
      for(int c=0;c<N;c++) if(!vis[c]){ int len=0,x=c; while(!vis[x]){vis[x]=1;cycList[ncy][len++]=x;x=sig[x];} lens[ncy]=len; ncy++; }
      if(ri(4)!=0){
        int cand[MX],ncd=0; for(int i=0;i<ncy;i++) if(lens[i]>=2) cand[ncd++]=i;
        if(ncd==0) continue;
        int ch=cand[ri(ncd)]; nc=lens[ch];
        for(int i=0;i<nc;i++) cols[i]=cycList[ch][i];
      } else { nc=N; for(int c=0;c<N;c++) cols[c]=c; }
      /* apply */
      swap_row_entries(r1,r2,cols,nc);
      A[na++]=r1; A[na++]=r2;
      /* affected pairs */
      int m2=0;
      for(int x=0;x<N;x++){ if(x==r1||x==r2) continue;
        int a=r1<x?r1:x, b=r1<x?x:r1; ai[m2]=a;bi[m2]=b;oldv[m2]=T[a][b];m2++;
        a=r2<x?r2:x; b=r2<x?x:r2; ai[m2]=a;bi[m2]=b;oldv[m2]=T[a][b];m2++; }
      { int a=r1<r2?r1:r2,b=r1<r2?r2:r1; ai[m2]=a;bi[m2]=b;oldv[m2]=T[a][b];m2++; }
      int delta=0;
      for(int i=0;i<m2;i++){ newv[i]=paircount(ai[i],bi[i]); delta+=newv[i]-oldv[i]; }
      int acc = (total+delta >= total) || (total+delta >= hist[(int)(it%LH)]); hist[(int)(it%LH)] = total;
      if(acc){ for(int i=0;i<m2;i++) T[ai[i]][bi[i]]=newv[i]; total+=delta;
        if(total>best){ best=total; write_file(out); printf("it=%lld best=%d T=%.3f\n",it,best,Temp); fflush(stdout);} }
      else { swap_row_entries(r1,r2,cols,nc); }
    } else {
      int c1=ri(N), c2=ri(N); if(c1==c2){continue;}
      int sig[MX];
      for(int r=0;r<N;r++) sig[r]=rowpos[c2][L[r][c1]];
      int ncy=0; for(int r=0;r<N;r++) vis[r]=0;
      for(int r=0;r<N;r++) if(!vis[r]){ int len=0,x=r; while(!vis[x]){vis[x]=1;cycList[ncy][len++]=x;x=sig[x];} lens[ncy]=len; ncy++; }
      int rws[MX], nr=0;
      if(ri(4)!=0){
        int cand[MX],ncd=0; for(int i=0;i<ncy;i++) if(lens[i]>=2) cand[ncd++]=i;
        if(ncd==0) continue;
        int ch=cand[ri(ncd)]; nr=lens[ch];
        for(int i=0;i<nr;i++) rws[i]=cycList[ch][i];
      } else { nr=N; for(int r=0;r<N;r++) rws[r]=r; }
      swap_col_entries(c1,c2,rws,nr);
      /* affected pairs: all pairs with at least one row in rws */
      char inA[MX]; for(int r=0;r<N;r++) inA[r]=0; for(int i=0;i<nr;i++) inA[rws[i]]=1;
      int m2=0;
      for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) if(inA[a]||inA[b]){ ai[m2]=a;bi[m2]=b;oldv[m2]=T[a][b];m2++; }
      int delta=0;
      for(int i=0;i<m2;i++){ newv[i]=paircount(ai[i],bi[i]); delta+=newv[i]-oldv[i]; }
      int acc = (total+delta >= total) || (total+delta >= hist[(int)(it%LH)]); hist[(int)(it%LH)] = total;
      if(acc){ for(int i=0;i<m2;i++) T[ai[i]][bi[i]]=newv[i]; total+=delta;
        if(total>best){ best=total; write_file(out); printf("it=%lld best=%d T=%.3f\n",it,best,Temp); fflush(stdout);} }
      else { swap_col_entries(c1,c2,rws,nr); }
    }
  }
  rebuild_pos(); recompute_all();
  printf("final score=%d (best=%d)\n",total,best);
  if(total>=best) write_file(out);
  return 0;
}
